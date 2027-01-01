#==============================================================================
 Tests of incompressible flow (src/kernel/solvers/incompressible).

     julia --project=. test/incompressible/runtests_standalone.jl [group ...]

 Groups: operators, pressure, order, advection, bc, density, scalar, slip, filter, inertial, curved, box3d, cavity (default: all). They also
 run under mpiexec, with the same tolerances.
==============================================================================#
include("setup_case.jl")
include("ghia.jl")
using Test

const ALL_GROUPS = ["operators", "pressure", "order", "advection", "bc", "density", "scalar", "slip", "filter", "inertial", "curved", "box3d", "cavity"]
const GROUPS = isempty(ARGS) ? ALL_GROUPS : copy(ARGS)
issubset(GROUPS, ALL_GROUPS) || error("unknown test group in $GROUPS; choose from $ALL_GROUPS")
on(g) = g in GROUPS
say(args...) = RANK == 0 && (println("  ", args...); flush(stdout))
sci(x) = @sprintf("%.2e", x)
const BDF2, CNAB3 = J.INS_IMEX(:BDF2), J.INS_IMEX(:CNAB3)
name(a) = a isa J.INS_IMEX ? string(a.scheme) : "SSPRK33"

err(case; over...) = (q = run_incomp(case; over...); errors(q...))

"""
Run `case` with another exact solution, exact(x..., t) -> (p, u, v(, w)), as initial and
boundary data (Dirichlet on every boundary that is not periodic).
"""
function err_exact(case, nd, exact; over...)
    setup_case(case; over...)                      # load the case's files, then replace two hooks
    @eval J const_exact() = $exact
    if nd == 2
        @eval J function user_bc_dirichlet!(q, coords, t::AbstractFloat, tag::String, qbdy::AbstractArray, nx, ny, qe, ::TOTAL)
            qbdy[2:3] .= q[1] .* const_exact()(coords[1], coords[2], t)[2:3]
        end
    else
        @eval J function user_bc_dirichlet!(q, coords, t::AbstractFloat, tag, qbdy::AbstractArray, nx, ny, nz,
                                            xmin, xmax, ymin, ymax, zmin, zmax, qe, ::TOTAL)
            qbdy[2:4] .= q[1] .* const_exact()(coords[1], coords[2], coords[3], t)[2:4]
        end
    end
    i, p, u = setup_case(case; over...)
    X = p.mesh.coords; n = p.mesh.npoin; ρ = u[1]
    for ip = 1:n
        a = exact(X[1:nd, ip]..., 0.0); e = exact(X[1:nd, ip]..., i[:tend])
        for c = 1:nd
            u[c*n + ip] = ρ*a[1+c]; p.qp.qe[ip, 1+c] = ρ*e[1+c]
        end
        p.qp.qe[ip, nd+2] = e[1]
    end
    _loaded[] = ""                                 # the next case reloads its own files
    return errors(Base.invokelatest(integrate, i, p, u)...)
end

if on("operators")
    @testset "operators" begin
        i, p, _ = setup_case("lidCavity2d"; nop = 4)
        s = p.ins; g, w, di = s.g, s.w, s.g.inner
        x, y = p.mesh.coords[1, :], p.mesh.coords[2, :]
        coef = @. 1 + 0.5sin(3x)*y
        a = reshape(@.(sin(7x + 3y) + x*y), :, 1); b = reshape(@.(cos(5x*y) - y), :, 1)
        Ka, Kb = similar(a), similar(a)
        J.ins_stiffness!(Ka, a, coef, g, w); J.ins_stiffness!(Kb, b, coef, g, w)
        @test J.ins_dot(di, b, Ka) ≈ J.ins_dot(di, a, Kb) rtol = 1e-12
        @test maximum(abs, J.ins_stiffness!(Kb, ones(g.npoin, 1), coef, g, w)) < 1e-12
        @test J.ins_dot(di, g.M, s.one) ≈ 1.0
        dv = zeros(g.npoin)
        @test maximum(abs, J.ins_divergence!(dv, [x.^2 .* y  -x .* y.^2], g, w) .* g.Minv) < 1e-11
        if NRANKS == 1
            d = J.ins_stiffness_diag(coef, g); e = zeros(g.npoin, 1)
            for ip = 1:97:g.npoin
                fill!(e, 0); e[ip] = 1
                @test J.ins_stiffness!(Kb, e, coef, g, w)[ip] ≈ d[ip] rtol = 1e-12
            end
        end
        # corner modes: E and Eᵀ are transposes, constants survive, sums are preserved
        Ea = copy(a); Ea[s.cm.isslave] .= 0; a0 = copy(Ea); J.ins_corner_fill!(Ea, s.cm)
        Eb = J.ins_corner_gather!(copy(b), s.cm, g)
        @test J.ins_dot(di, Ea, b) ≈ J.ins_dot(di, a0, Eb) rtol = 1e-12
        @test J.ins_dot(di, Eb, s.one) ≈ J.ins_dot(di, b, s.one) rtol = 1e-12
        one_ = reshape(copy(s.onep), :, 1); J.ins_corner_fill!(one_, s.cm)
        @test one_ ≈ ones(g.npoin, 1)
    end
end

if on("pressure")
    # a rough right-hand side; the density jumps across a circle (sphere)
    @testset "pressure solve, multilevel against Jacobi" begin
        function solve_p(p, ratio)
            s = p.ins; g = s.g; X = p.mesh.coords
            mid = [(J.ins_max(g.inner, maximum(X[c, :])) - J.ins_max(g.inner, -minimum(X[c, :])))/2 for c = 1:g.nd]
            L = 2*(J.ins_max(g.inner, maximum(X[1, :])) - mid[1])
            r(ip) = sqrt(sum(abs2, X[c, ip] - mid[c] for c = 1:g.nd))/L
            s.ρinv .= [1/(1 + (ratio-1)*(1 - tanh((r(ip) - 0.25)/0.03))/2) for ip = 1:g.npoin]
            s.Kρ .= J.ins_stiffness_diag(s.ρinv, g)
            for c = 1:g.nd, ip = 1:g.npoin
                s.V[ip, c] = sum(sin(20*(X[d, ip] - mid[d])/L + c + d) for d = 1:g.nd)
            end
            J.ins_project_bc!(s.V, s.bc); J.ins_divergence!(s.dv, s.V, g, s.w)
            fill!(s.φ, 0.0)
            J.ins_poisson!(s, s.φ, 1.0)
            x = s.φ[:, 1]; J.ins_fix_constant!(x, s)
            return x, s.cgp.iters
        end
        for (case, over) in (("lidCavity2d", (nop = 6,)), ("channel2d", (nop = 4,)),
                             ("abc3d", (nop = 4, gmsh_filename = "./meshes/gmsh_grids/hexa_TFI_10x1x10.msh"))), ratio in (1, 1000)
            a = map((:jacobi, :multilevel)) do pc
                Base.invokelatest(solve_p, setup_case(case; incomp_precond = pc, incomp_rtol_p = 1e-10, over...)[2], ratio)
            end
            x, n = first.(a), last.(a)
            say(case, ", density ratio ", ratio, ": ", n[1], " iterations with Jacobi, ", n[2], " multilevel")
            @test n[2] < 40 && maximum(abs, x[1] - x[2]) < 1e-6*maximum(abs, x[1])
        end
    end
end

if on("order")
    @testset "Taylor-Green, order in time" begin
        for alg in (BDF2, CNAB3)
            e = [err("taylorGreen2d"; ode_solver = alg, Δt = dt) for dt in (0.05, 0.025)]
            ou, op = log2.(e[1] ./ e[2]); say(name(alg), " order: u ", round(ou; digits = 2), ", p ", round(op; digits = 2))
            @test 1.9 < ou < 2.1 && 1.9 < op < 2.1
        end
        e = err("taylorGreen2d"; Δt = 0.01); say("SSPRK33 eu ", sci(e[1]), " ep ", sci(e[2]))
        @test all(e .< 2e-8)
        # a stop that is not a multiple of Δt: one short step, then a much longer one
        for alg in (BDF2, CNAB3)
            i, p, u = setup_case("taylorGreen2d"; ode_solver = alg, Δt = 0.025)
            e = errors(Base.invokelatest(integrate, i, p, u; tstops = [0.5, 0.505])...)
            say(name(alg), " with an irregular stop: eu ", sci(e[1])); @test e[1] < 2e-5
        end
        # only ν = μ/ρ matters for the velocity, and p scales with ρ
        a = err("taylorGreen2d"; ode_solver = BDF2, Δt = 0.05)
        b = err("taylorGreen2d"; ode_solver = BDF2, Δt = 0.05, rho0 = 2.5, μ = [0.0, 0.125, 0.125])
        @test b[1] ≈ a[1] rtol = 1e-3
        @test b[2] ≈ 2.5a[2] rtol = 1e-3
    end
end

# In Taylor-Green flow the advection is a gradient: only this group sees an error in it.
if on("advection")
    @testset "Kovasznay flow, Re = 40" begin
        λ = 20 - sqrt(400 + 4π^2)
        kov(x, y, t) = (-0.5*exp(2λ*x), 1 - exp(λ*x)*cos(2π*y), λ/(2π)*exp(λ*x)*sin(2π*y))
        for (alg, nop, dt, tol) in ((BDF2, 3, 0.0025, 1e-4), (CNAB3, 3, 0.0025, 1e-4), (BDF2, 5, 0.001, 5e-6), (J.SSPRK33(), 4, 0.001, 1e-5))
            e = err_exact("channel2d", 2, kov; nop = nop, Δt = dt, tend = 0.05, ode_solver = alg, μ = [0.0, 0.025, 0.025])
            say("Kovasznay ", name(alg), " nop ", nop, " eu ", sci(e[1]), " ep ", sci(e[2]))
            @test e[1] < tol && e[2] < 2e-3
        end
    end
end

if on("bc")
    @testset "inflow, outlet, no slip, free slip" begin
        e = err("channel2d"; Δt = 0.05, tend = 6.0); say("channel2d from rest: eu ", sci(e[1]), " ep ", sci(e[2]))
        @test e[1] < 2e-6 && e[2] < 5e-4
    end
    if NRANKS == 1
        @testset "1D, unsteady inflow and body force" begin
            for alg in (J.SSPRK33(), BDF2)
                e = err("channel1d"; ode_solver = alg); say("channel1d ", name(alg), " eu ", sci(e[1]), " ep ", sci(e[2]))
                @test e[1] < 5e-5 && e[2] < 2e-3
            end
        end
    end
end

if on("density")
    # density carried by a uniform flow: mass and momentum use the same fluxes, so u stays uniform
    @testset "advected density, ratio 10" begin
        for alg in (J.SSPRK33(), BDF2)
            over = (μ = [0.0, 0.01, 0.01], tend = 0.25, Δt = 0.005, ode_solver = alg)
            setup_case("taylorGreen2d"; over...)
            @eval J function user_flux!(F, G, SD::NSD_2D, q, qe, mesh::St_mesh, ::CL, ::TOTAL; neqs = 3, ip = 1)
                u = q[2]/q[1]; v = q[3]/q[1]
                F[1] = q[2]; F[2] = q[2]*u; F[3] = q[3]*u
                G[1] = q[3]; G[2] = q[2]*v; G[3] = q[3]*v
            end
            i, p, u = setup_case("taylorGreen2d"; over...)
            X = p.mesh.coords; n = p.mesh.npoin
            r(x, y) = 1 + 9exp(-4*(sin(x/2)^2 + sin(y/2)^2))
            for ip = 1:n
                u[ip] = r(X[1, ip], X[2, ip]); u[n+ip] = u[ip]; u[2n+ip] = 0.5u[ip]
            end
            q, pr, p = Base.invokelatest(integrate, i, p, u)
            on_ = p.ins.g.M .> 0
            @test maximum(abs, (q[:, 2] ./ q[:, 1] .- 1)[on_]) < 1e-11
            @test maximum(abs, (q[:, 3] ./ q[:, 1] .- 0.5)[on_]) < 1e-11
            eρ = maximum(abs(q[k, 1] - r(X[1, k] - 0.25, X[2, k] - 0.125)) for k = 1:n if on_[k])
            say("advected density ", name(alg), ": error ", sci(eρ)); @test eρ < 2e-3
        end
        _loaded[] = ""
    end
    # stratified fluid at rest under gravity in a closed box: ∇p = -ρ g, u = 0
    @testset "hydrostatic balance, ratio 10" begin
        for alg in (J.SSPRK33(), BDF2)
            over = (nop = 5, tend = 0.1, Δt = 0.0025, ode_solver = alg, lsource = true)
            setup_case("lidCavity2d"; over...)
            @eval J user_bc_dirichlet!(q, coords, t::AbstractFloat, tag::String, qbdy::AbstractArray, nx, ny, qe, ::TOTAL) = (qbdy[2] = 0.0; qbdy[3] = 0.0)
            @eval J user_source!(S, q, qe, npoin::Int64, ::CL, ::TOTAL; kwargs...) = (S[1] = 0.0; S[2] = 0.0; S[3] = -q[1])
            i, p, u = setup_case("lidCavity2d"; over...)
            Y = p.mesh.coords[2, :]; n = p.mesh.npoin
            u[1:n] .= 5.5 .- 4.5 .* tanh.((Y .- 0.5) ./ 0.2)
            q, pr, p = Base.invokelatest(integrate, i, p, u)
            umax = J.ins_max(p.ins.g.inner, maximum(abs, q[:, 2:3] ./ q[:, 1]))
            pe = -(5.5 .* Y .- 0.9 .* log.(cosh.((Y .- 0.5) ./ 0.2)))
            d = pr .- pe; d .-= J.ins_dot(p.ins.g.inner, d, p.ins.g.M)
            ep = J.ins_max(p.ins.g.inner, maximum(abs, d))
            say("hydrostatic ", name(alg), ": max |u| ", sci(umax), ", pressure error ", sci(ep))
            @test umax < 1e-3 && ep < 1e-2
        end
        _loaded[] = ""
    end
end

if on("scalar")
    # an equation after the momentum: temperature
    @testset "natural convection, Ra = 1e4" begin
        q, pr, p = run_incomp("heatedCavity2d"; tend = 60.0)
        s = p.ins; g = s.g
        Nu = 1 + J.ins_dot(g.inner, q[:, 2] .* q[:, 4], g.M)/p.inputs[:μ][4]
        T = [J.ins_max(g.inner, maximum(q[:, 4])), J.ins_max(g.inner, -minimum(q[:, 4]))]
        say("Nusselt number ", round(Nu; digits = 4), " (de Vahl Davis: 2.243)")
        @test abs(Nu - 2.243) < 0.01
        @test T[1] < 1 + 1e-6 && T[2] < 1e-6
        # both kinds of integrator agree
        a = [run_incomp("heatedCavity2d"; tend = 1.0, over...)[1] for over in
             ((ode_solver = BDF2, Δt = 0.02), (ode_solver = BDF2, Δt = 0.01), (ode_solver = CNAB3, Δt = 0.01), (ode_solver = J.SSPRK33(), Δt = 0.002))]
        d = [J.ins_max(g.inner, maximum(abs, a[k][:, 2:4] - a[4][:, 2:4])) for k = 1:3]
        say("difference from SSPRK33: BDF2 ", sci(d[1]), " -> ", sci(d[2]), ", CNAB3 ", sci(d[3]))
        @test d[2] < 0.4d[1] && d[2] < 1e-3 && d[3] < 1e-3
    end
end

if on("slip")
    # ψ = sin(πx) sin(πy) in a box turned by 30°: decaying vortex, no flow through the walls and
    # no shear stress on them
    @testset "free slip on slanted walls" begin
        α = π/6; R = [cos(α) -sin(α); sin(α) cos(α)]
        function turned_mesh()
            l = readlines(joinpath(pkgdir(J), "meshes/gmsh_grids/hexa_TFI_10x10_LID.msh"))
            k = findfirst(==("\$Nodes"), l) + 2
            while l[k] != "\$EndNodes"
                n = parse(Int, split(l[k])[4])
                for i = k+n+1:k+2n
                    X = parse.(Float64, split(l[i]))
                    l[i] = join([R*X[1:2]; X[3]], " ")
                end
                k += 2n + 1
            end
            path = joinpath(mktempdir(), "turned.msh")
            write(path, join(l, "\n") * "\n")
            return path
        end
        mesh = MPI.bcast(RANK == 0 ? turned_mesh() : "", 0, MPI.COMM_WORLD)
        ν = 0.02
        function exact(X, t)
            x, y = R'*X; F = exp(-2ν*π^2*t)
            v = R*[sin(π*x)*cos(π*y), -cos(π*x)*sin(π*y)]*F
            return v[1], v[2], (cos(2π*x) + cos(2π*y))*F^2/4
        end
        for (alg, nop, dt) in ((BDF2, 6, 0.0025), (J.SSPRK33(), 4, 0.001))
            over = (gmsh_filename = mesh, nop = nop, Δt = dt, tend = 0.25, μ = [0.0, ν, ν], ode_solver = alg)
            setup_case("lidCavity2d"; over...)
            @eval J function user_bc_dirichlet!(q, coords, t::AbstractFloat, tag::String, qbdy::AbstractArray, nx, ny, qe, ::TOTAL)
                qn = q[2]*nx + q[3]*ny
                qbdy[2] = q[2] - qn*nx; qbdy[3] = q[3] - qn*ny
            end
            i, p, u = setup_case("lidCavity2d"; over...)
            X = p.mesh.coords; n = p.mesh.npoin
            for ip = 1:n
                u[n+ip], u[2n+ip], _ = exact(X[1:2, ip], 0.0)
                p.qp.qe[ip, 2:4] .= exact(X[1:2, ip], 0.25)
            end
            e = errors(Base.invokelatest(integrate, i, p, u)...)
            say("slanted slip ", name(alg), ": eu ", sci(e[1]), " ep ", sci(e[2]))
            @test e[1] < 1e-4 && e[2] < 1e-3
            _loaded[] = ""
        end
    end
end

if on("filter")
    @testset "filter" begin
        d = map((false, true)) do lf
            q, pr, p = run_incomp("lidCavity2d"; tend = 1.0, Δt = 0.01, lfilter = lf, mu_x = 0.1, mu_y = 0.1)
            J.ins_diagnostics(p.ins, p, q[:, 2:3] ./ q[:, 1], 1.0)[1:2]
        end
        say("cavity without and with filter: |div u| ", sci(d[1][2]), " ", sci(d[2][2]), ", KE ", sci(d[1][1]), " ", sci(d[2][1]))
        @test d[2][2] < 1.5d[1][2] && d[1][1] != d[2][1]
    end
end

if on("inertial")
    # Hardly any viscosity: nothing hides energy created by the advection or by the time scheme.
    @testset "advection creates no energy" begin
        i, p, u = setup_case("taylorGreen2d"; nop = 5, lvisc = false)
        s = p.ins; g = s.g; n = g.npoin; X = p.mesh.coords
        for ip = 1:n                                 # not divergence-free
            u[n+ip]  = exp(sin(X[1, ip] + 0.3) + cos(2X[2, ip]))
            u[2n+ip] = exp(cos(X[1, ip]) + sin(X[2, ip] + 0.7))
        end
        function power(skew)
            s.skew = skew; s.split = true
            du = similar(u); J.rhs!(du, copy(u), p, 0.0); s.split = false
            return sum(J.ins_dot(g.inner, u[c*n+1:(c+1)*n], g.M .* du[c*n+1:(c+1)*n]) for c = 1:2)
        end
        a, b = Base.invokelatest(power, false), Base.invokelatest(power, true)
        say("rate of change of the energy: conservative form ", sci(a), ", skew-symmetric ", sci(b))
        @test abs(b) < 1e-12*abs(a)
    end
    @testset "shear layer, Re = 1e4, under-resolved" begin
        for (alg, σ) in ((BDF2, 0.0), (CNAB3, 0.0), (BDF2, 6.0))
            i, p, u = setup_case("taylorGreen2d"; gmsh_filename = "./meshes/gmsh_grids/hexa_TFI_10x10_unitsquare.msh",
                                 nop = 5, Δt = 0.005, tend = 2.4, μ = [0.0, 2e-4, 2e-4], ode_solver = alg, incomp_filter_rate = σ)
            g = p.ins.g; n = g.npoin; X = p.mesh.coords
            for ip = 1:n
                x, y = X[1, ip], X[2, ip]            # [-1, 1]²
                u[n+ip]  = y <= 0 ? tanh(15y + 7.5) : tanh(7.5 - 15y)
                u[2n+ip] = 0.05sin(π*(x + 1))
                p.qp.qe[ip, 2:3] .= 0
            end
            energy(v) = 0.5sum(J.ins_dot(g.inner, v[c*n+1:(c+1)*n].^2, g.M) for c = 1:2)/4
            k0 = energy(u)
            q, pr, p = Base.invokelatest(integrate, i, p, u)
            k1 = energy(vec(q))
            say("shear layer ", name(alg), ", filter rate ", σ, ": energy ", round(k0; digits = 5), " -> ", round(k1; digits = 5))
            @test k1 < k0 && abs(k1 - 0.42506) < 1e-3      # 0.42506 at order 12
        end
    end
end

if on("curved")
    """
    Drag and lift coefficients of the cylinder: F_d = -∫ μ∇u_d·∇ψ + ∫ p ∂_dψ, where ψ is 1 on its
    nodes and 0 on all others. Every sum is over elements, so it holds on several ranks.
    """
    function cylinder_force(q, pr, p)
        g, w, di = p.ins.g, p.ins.w, p.ins.g.inner; n = g.npoin
        ψ = [Float64(hypot(p.mesh.coords[1, ip] - 0.2, p.mesh.coords[2, ip] - 0.2) < 0.05 + 1e-9) for ip = 1:n]
        Kψ = zeros(n, 1); J.ins_stiffness!(Kψ, reshape(ψ, :, 1), fill(Float64(p.visc_coeff[2]), n), g, w)
        G = zeros(n, 2); J.ins_gradient!(G, ψ, g, w)
        return [20*(J.ins_dot(di, pr, G[:, d]) - J.ins_dot(di, q[:, 1+d], Kψ[:, 1])) for d = 1:2]
    end
    @testset "cylinder in a channel, Re = 20" begin
        # Schäfer & Turek (1996): drag 5.5795, lift 0.0106
        f = map((true, false)) do exact
            geo = exact ? Dict("cylinder" => (:circle, 0.2, 0.2, 0.05)) : Dict{String,Any}()
            q, pr, p = run_incomp("cylinder2d"; nop = 5, μ = [0.0, 0.005, 0.005], Δt = 0.001, tend = 2.0, exact_geometry = geo)
            c = cylinder_force(q, pr, p)
            say("cylinder ", exact ? "curved" : "straight", ": drag ", round(c[1]; digits = 4), ", lift ", round(c[2]; digits = 4)); c
        end
        @test abs(f[1][1] - 5.5795) < 0.03 && abs(f[1][2] - 0.0106) < 0.004
        @test abs(f[1][1] - 5.5795) < 0.5abs(f[2][1] - 5.5795)     # the curved wall matters
    end
end

if on("box3d")
    @testset "3D ABC flow" begin
        e = [err("abc3d"; tend = 0.1, Δt = dt) for dt in (0.02, 0.01)]
        say("abc3d BDF2 eu ", sci(e[1][1]), " -> ", sci(e[2][1]))
        @test e[2][1] < 5e-4 && log2(e[1][1]/e[2][1]) > 1.8
        e = err("abc3d"; tend = 0.02, Δt = 0.002, ode_solver = J.SSPRK33()); say("abc3d SSPRK33 eu ", sci(e[1]))
        @test e[1] < 1e-4
    end
    @testset "closed 3D box (edges and vertices)" begin
        L = 1.0e4; ν = 0.05L                       # 20 x 10 x 20 km: also a test of the scaling
        function abc(x, y, z, t)
            k = π/L; F = exp(-ν*k^2*t)
            u = (sin(k*z) + 0.6cos(k*y))*F; v = (0.8sin(k*x) + cos(k*z))*F; w = (0.6sin(k*y) + 0.8cos(k*x))*F
            return (-0.5*(u^2 + v^2 + w^2), u, v, w)
        end
        e = [err_exact("abc3d", 3, abc; nop = nop, μ = [0.0, ν, ν, ν], Δt = 0.005L, tend = 0.05L,
                       gmsh_filename = "./meshes/gmsh_grids/hexa_TFI_2x2x2.msh") for nop in (5, 7)]
        say("box3d eu ", sci(e[1][1]), " (nop 5) ", sci(e[2][1]), " (nop 7)")
        @test e[2][1] < 2e-3 && e[2][1] < e[1][1]
    end
end

if on("cavity")
    @testset "lid-driven cavity, Re = 100" begin
        q, pr, p = run_incomp("lidCavity2d"; nop = 4, Δt = 0.01, tend = 10.0)
        s = p.ins
        e = J.ins_max(s.g.inner, ghia_error(q[:, 2:3], p)[1]); pm = J.ins_max(s.g.inner, maximum(abs, pr))
        say("cavity: largest difference with Ghia et al. ", round(e; digits = 4), ", max |p| ", round(pm; digits = 2))
        @test e < 0.02
        @test pm < 5                               # grew without bound before corner_modes.jl
    end
end
