#=============================================================================
 incompressible/projection.jl -- incompressible flow on the conservation-law path.

 The state is q = [ρ, ρu (, ρv (, ρw)), ...] and the case writes its fluxes without the
 pressure. rhs! assembles advection, viscosity and sources as for any other system;
 ins_project_rhs! is then called from _build_rhs!, after the global assembly and before
 the boundary constraints. With a = du/dt without pressure, it finds p such that

     ∇·(a - ∇p/ρ) = -γ ∇·u,      γ = 1/Δt,

 and adds -∇p to the momentum tendency. The right-hand side is zero for a divergence-free
 state; it stops the errors of the linear solves (and of the initial data, a filter, ...)
 from accumulating. Any explicit integrator can therefore be used. integrator.jl has
 one that treats viscosity implicitly.

 At a node with prescribed velocity du/dt is known, so a is replaced by it before the
 divergence is taken: the pressure needs no boundary condition of its own there.
=============================================================================#

mutable struct InsSolver
    g::InsGeometry
    w::InsWork
    bc::InsBC
    cm::InsCornerModes
    split::Bool                 # true while an integrator asks rhs! for the explicit part only
    γ::Float64                  # 1/Δt
    own_p::Bool                 # p belongs to the current state (INS_IMEX), not to a stage
    p::Vector{Float64}
    pout::Vector{Float64}       # pressure of the state being written
    pf::Matrix{Float64}         # scratch, pressure with its slaved values
    φ::Matrix{Float64}
    A::Matrix{Float64}          # acceleration without pressure
    U::Matrix{Float64}
    B::Matrix{Float64}          # du/dt prescribed on the boundary
    V::Matrix{Float64}
    G::Matrix{Float64}          # scratch, gradient
    dv::Vector{Float64}         # scratch, divergence
    ρinv::Vector{Float64}
    Kρ::Vector{Float64}         # diagonal of the pressure operator
    skew::Bool
    R::Matrix{Float64}          # scratch, correction of the advection
    one::Vector{Float64}        # 1 on the nodes that belong to an element
    onep::Vector{Float64}       # 1 on the nodes that carry a pressure unknown
    onepnorm2::Float64
    cgu::InsCG
    cgp::InsCG
    cgs::InsCG                  # equations after the momentum (INS_IMEX)
    ml::Union{Nothing,InsMultilevel}    # preconditioner of the pressure solve; nothing: Jacobi
    hmin::Vector{Float64}
    flux_warned::Bool
end

# Pressure of the state being written, for user_uout! (write_output.jl)
const INS_PRESSURE = Ref{Vector{Float64}}(Float64[])

# Distance from each node to its nearest neighbour along the element lines.
function ins_node_spacing(g::InsGeometry, coords)
    h = fill(Inf, g.npoin)
    for e = 1:g.nelem, q = 1:g.nq, r = 1:g.nd
        st = g.ngl^(r-1)
        (q-1) ÷ st % g.ngl + 1 < g.ngl || continue
        a, b = g.conn[q, e], g.conn[q+st, e]
        d = sqrt(sum(abs2, coords[c, a] - coords[c, b] for c = 1:g.nd))
        h[a] = min(h[a], d); h[b] = min(h[b], d)
    end
    return h
end

function build_ins_solver(params, inputs)
    comm = get_mpi_comm()
    check_incompressible_inputs(inputs, params, comm)
    mesh = params.mesh
    nd   = mesh.SD isa NSD_1D ? 1 : mesh.SD isa NSD_2D ? 2 : 3
    g    = build_ins_geometry(mesh, params.metrics, params.basis.dψ, params.ω, nd, Int(params.neqs), comm)
    np   = g.npoin
    bc   = build_ins_bc(params.bc_cons, g, params, inputs)
    one  = Float64.(g.M .> 0)
    ρinv = [g.M[ip] > 0 ? 1/params.qp.qn[ip, 1] : 1.0 for ip = 1:np]
    cm   = build_corner_modes(g, bc)
    onep = one .* .!cm.isslave
    z()  = zeros(np); zv() = zeros(np, nd)
    mi   = Int(inputs[:incomp_maxiter])
    return InsSolver(g, InsWork(g), bc, cm, false, 1/Float64(inputs[:Δt]), false, z(), z(), zeros(np, 1), zeros(np, 1),
                     zv(), zv(), zv(), zv(), zv(), z(), ρinv, ins_stiffness_diag(ρinv, g),
                     inputs[:incomp_advection] === :skew, zeros(np, params.neqs-1),
                     one, onep, ins_dot(g.inner, onep, onep),
                     InsCG(np, nd, mi, Float64(inputs[:incomp_rtol_u])),
                     InsCG(np, 1,  mi, Float64(inputs[:incomp_rtol_p])),
                     InsCG(np, 1,  mi, Float64(inputs[:incomp_rtol_u])),
                     inputs[:incomp_precond] === :multilevel ? build_ins_multilevel(g, bc, mesh) : nothing,
                     ins_node_spacing(g, mesh.coords), false)
end

ins_remove_mean!(x, s::InsSolver) = (x .-= (ins_dot(s.g.inner, x, s.onep)/s.onepnorm2) .* s.onep; x)

# 1/ρ from the state, and the operator diagonal when it changed
function ins_update_density!(s::InsSolver, ρ)
    change = 0.0
    @inbounds for ip = 1:s.g.npoin
        s.g.M[ip] > 0 || continue
        r = 1/ρ[ip]
        change = max(change, abs(r/s.ρinv[ip] - 1))
        s.ρinv[ip] = r
    end
    ins_max(s.g.inner, change) > 1e-13 && (s.Kρ .= ins_stiffness_diag(s.ρinv, s.g))
    return nothing
end

"""
    ins_poisson!(s, x, scale)

Solve for the pressure unknowns `x`: on entry `s.dv = ∫ψ ∇·v` (assembled) and the
equation is `∫ψ ∇·(v - ∇x/ρ) = 0`; `x` holds the initial guess, and the outlet values.
`scale` is the size of v. The operator is the stiffness matrix ∫ 1/ρ ∇ψ·∇x. The discrete
divergence of the discrete gradient would keep ∇·u = 0 exactly, but with velocity and pressure
of the same order it has spurious null modes: runs with prescribed velocities all round blew up.
"""
function ins_poisson!(s::InsSolver, x, scale::Float64)
    g, w, di = s.g, s.w, s.g.inner
    pf, r = s.pf, s.cgp.r
    function A!(Y, X)
        copyto!(pf, X)
        s.cm.any && ins_corner_fill!(pf, s.cm)
        ins_stiffness!(Y, pf, s.ρinv, g, w)
        s.cm.any && ins_corner_gather!(Y, s.cm, g)
        return Y
    end
    function project!(X)
        if s.bc.has_p
            @inbounds for ip in s.bc.pnode
                X[ip, 1] = 0.0
            end
        else
            ins_remove_mean!(X, s)
        end
        return X
    end
    s.cm.any && ins_corner_gather!(s.dv, s.cm, g)
    @views @. r[:, 1] = -s.dv
    project!(r)
    bn = ins_norm(di, r)
    x[s.cm.isslave, 1] .= 0.0
    A!(s.cgp.Ap, x)
    @. r -= s.cgp.Ap
    dinv = @. ifelse(s.onep > 0, 1/s.Kρ, 0.0)
    @views @. s.cgp.z[:, 1] = sqrt(g.M*s.Kρ/s.ρinv)
    floor_ = 1e-14*scale*ins_norm(di, s.cgp.z)
    if s.ml === nothing
        ins_pcg!(x, s.cgp, A!, project!, dinv, di; bnorm = bn, atol = floor_)
    else
        # inside the preconditioner only the outlets are imposed; the mean is removed by CG
        K!(Y, X) = (A!(Y, X); s.bc.has_p && (@views Y[s.bc.pnode, 1] .= 0.0); Y)
        s.bc.has_p && (dinv[s.bc.pnode] .= 0.0)
        ins_update_multilevel!(s.ml, K!, dinv, s.ρinv, g)
        prec(z, r) = ins_multilevel!(z, r, s.ml, K!, dinv, s.onep, g)
        ins_pcg!(x, s.cgp, A!, project!, prec, di; bnorm = bn, atol = floor_)
    end
    s.cm.any && ins_corner_fill!(x, s.cm)
    return x
end

# zero mean when nothing fixes the constant
function ins_fix_constant!(p, s::InsSolver)
    s.bc.has_p && return p
    p .-= (ins_dot(s.g.inner, p, s.g.M)/ins_dot(s.g.inner, s.one, s.g.M)) .* s.one
    return p
end

# prescribed velocities must balance when there is no outlet
function ins_check_flux!(s::InsSolver, U, t)
    (s.bc.has_p || s.flux_warned) && return nothing
    g, di = s.g, s.g.inner
    ins_divergence!(s.dv, U, g, s.w)
    net  = ins_dot(di, s.dv, s.one)
    umag = sqrt(ins_max(di, maximum(sum(abs2, U; dims = 2))))
    vol  = ins_dot(di, g.M, s.one)
    if abs(net) > 1e-8*umag*vol^((g.nd-1)/g.nd)
        s.flux_warned = true
        MPI.Comm_rank(di.comm) == 0 &&
            @warn "Incompressible solver: the prescribed velocities have a net flux through the boundary and there is no outlet. Mass cannot be conserved." net_flux=net t
    end
    return nothing
end

"""
    ins_skew_rhs!(RHS, q, neqs, s)

Replace the advection -∇·(mφ) in the tendencies (m momentum, φ = q/ρ) by
-1/2 [∇·(mφ) + m·∇φ] + φ/2 dρ/dt. The two are equal when ∇·m = -dρ/dt. The first form creates
kinetic energy where the discrete ∇·u is not zero and through products of nodal values, enough
to make a run at high Reynolds number blow up; the second creates none.
"""
function ins_skew_rhs!(RHS, q, neqs, s::InsSolver)
    g = s.g
    ins_update_density!(s, @view q[:, 1])
    ins_skew_correction!(s.R, q, s.ρinv, neqs, g, s.w)
    @inbounds for k = 2:neqs, ip = 1:g.npoin
        RHS[ip, k] += s.R[ip, k-1] + 0.5*q[ip, k]*s.ρinv[ip]*RHS[ip, 1]
    end
    return nothing
end

"""
    ins_project_rhs!(params, time)

Add the pressure force to the assembled momentum tendency `params.RHS` (not yet divided by
the mass matrix) of the state `params.uaux`, and apply the boundary constraints to it.
"""
function ins_project_rhs!(params, time)
    s   = params.ins
    RHS = params.RHS
    q   = params.uaux
    s.skew && ins_skew_rhs!(RHS, q, Int(params.neqs), s)
    if s.split                              # the integrator does its own projection
        params.bc_cons === nothing || apply_bc_constraints_rhs!(RHS, params.bc_cons)
        return nothing
    end
    g, w, nd = s.g, s.w, s.g.nd
    ρ = @view q[:, 1]
    ins_update_density!(s, ρ)
    @inbounds for c = 1:nd, ip = 1:g.npoin
        u = q[ip, 1+c]*s.ρinv[ip]
        s.U[ip, c] = u
        s.A[ip, c] = (RHS[ip, 1+c] - u*RHS[ip, 1])*g.Minv[ip]*s.ρinv[ip]
    end
    # du/dt of the prescribed velocities, centred difference over one step
    h = 0.5/s.γ
    ins_bc_velocity!(s.B, s.bc, params.bc_cons, q, ρ, time + h, params, g)
    ins_bc_velocity!(s.V, s.bc, params.bc_cons, q, ρ, time - h, params, g)
    @. s.B = (s.B - s.V)*s.γ
    ins_check_flux!(s, s.U, time)

    # v = a + γu minus the previous pressure force: only the change of p is left to the
    # stiffness matrix, which is not exactly the divergence of the gradient
    ins_project_bc!(s.A, s.bc)
    @. s.V = s.A + s.B + s.γ*s.U
    scale = sqrt(ins_max(g.inner, maximum(sum(abs2, s.V; dims = 2))))
    @views s.p[s.bc.pnode] .= s.bc.pval
    ins_gradient!(s.G, s.p, g, w)
    @. s.G *= s.ρinv*g.Minv
    ins_project_bc!(s.G, s.bc)
    @. s.V -= s.G
    ins_divergence!(s.dv, s.V, g, w)
    fill!(s.φ, 0.0)
    ins_poisson!(s, s.φ, scale)
    @views s.p .+= s.φ[:, 1]
    ins_fix_constant!(s.p, s)
    ins_gradient!(s.G, s.p, g, w)
    @views RHS[:, 2:nd+1] .-= s.G
    if params.bc_cons !== nothing
        apply_bc_constraints_rhs!(RHS, params.bc_cons)
        @inbounds for c = 1:nd, ip in s.bc.node
            s.bc.fixed[ip, c] && (RHS[ip, 1+c] = g.M[ip]*ρ[ip]*s.B[ip, c])
        end
    end
    return nothing
end

"""
Before an output: the pressure that belongs to the state `u` (an explicit integrator leaves
the one of its last stage, so it is solved for again), and one line of diagnostics.
"""
function ins_before_output!(u, params, t)
    s = params.ins
    g, di, nd = s.g, s.g.inner, s.g.nd
    n = max(s.cgp.nsolve, 1); nu = max(s.cgu.nsolve, 1)
    ip_, iu_, nf = s.cgp.total/n, s.cgu.total/nu, s.cgp.nfail + s.cgu.nfail + s.cgs.nfail
    if s.own_p
        for c = 1:nd, ip = 1:g.npoin
            s.U[ip, c] = u[c*g.npoin + ip]*s.ρinv[ip]
        end
    else
        keep = copy(s.p); v = copy(u)
        rhs!(similar(v), v, params, t)
        copyto!(s.pout, s.p); copyto!(s.p, keep)
    end
    params.SD isa NSD_1D && params.inputs[:lperiodic_1d] && (s.pout[params.mesh.npoin_linear] = s.pout[1])
    INS_PRESSURE[] = s.pout
    ke, div, cfl = ins_diagnostics(s, params, s.U, 1/s.γ)
    if MPI.Comm_rank(di.comm) == 0
        @printf(" #  incompressible: t = %.6g  KE %.8e  |div u| %.2e  CFL %.2f  CG its/solve: p %.1f, u %.1f\n",
                t, ke, div, cfl, ip_, iu_)
        nf > 0 && @warn "Incompressible solver: linear solves stopped at :incomp_maxiter without reaching their tolerance." solves=nf
    end
    return nothing
end

"Kinetic energy, L2 norm of ∇·u (tested against the pressure space) and advective CFL."
function ins_diagnostics(s::InsSolver, params, U, Δt)
    g, di = s.g, s.g.inner
    ke = 0.0; cfl = 0.0
    @inbounds for ip = 1:g.npoin
        g.M[ip] > 0 || continue
        u2 = 0.0
        for c = 1:g.nd
            u2 += U[ip, c]^2
        end
        ke += 0.5*di.w[ip]*g.M[ip]*u2/s.ρinv[ip]
        cfl = max(cfl, sqrt(u2)*Δt/s.hmin[ip])
    end
    di.parallel && (ke = MPI.Allreduce(ke, MPI.SUM, di.comm); cfl = MPI.Allreduce(cfl, MPI.MAX, di.comm))
    ins_divergence!(s.dv, U, g, s.w)
    s.cm.any && ins_corner_gather!(s.dv, s.cm, g)
    s.dv[s.bc.pnode] .= 0.0
    return ke, sqrt(ins_dot(di, s.dv, s.dv .* g.Minv)), cfl
end

function check_incompressible_inputs(inputs, params, comm)
    bad(msg) = error("Incompressible flow (:lincompressible => true): ", msg)
    nd = params.SD isa NSD_1D ? 1 : params.SD isa NSD_2D ? 2 : 3
    inputs[:backend] == CPU() || bad("only the CPU backend is supported.")
    params.AD isa ContGal     || bad("only continuous Galerkin is supported.")
    params.QT isa Inexact     || bad("only inexact (collocated LGL) quadrature is supported.")
    inputs[:SOL_VARS_TYPE] isa TOTAL || bad("use :SOL_VARS_TYPE => TOTAL().")
    params.laguerre && bad("semi-infinite (Laguerre) elements are not supported.")
    for k in (:ladapt, :lamr, :lrestart, :lrestart_vtk, :lrestart_amr, :lmoist)
        get(inputs, k, false) == true && bad(":$k is not supported.")
    end
    inputs[:energy_equation] == "energy" &&
        bad(":energy_equation => \"energy\" adds compressible viscous heating to the equation after the momentum; remove it.")
    inputs[:incomp_advection] in (:skew, :conservative) || bad(":incomp_advection must be :skew or :conservative.")
    inputs[:incomp_precond] in (:multilevel, :jacobi) || bad(":incomp_precond must be :multilevel or :jacobi.")
    nd == 1 && MPI.Comm_size(comm) > 1 && bad("1D meshes are serial; run on one rank.")
    params.neqs >= nd+1 ||
        bad("the state must start with the density and $nd momentum components; the case declares $(params.neqs) variables.")
    all(>(0), @view params.qp.qn[1:params.mesh.npoin_linear, 1]) || bad("the initial density must be positive.")
    if inputs[:ode_solver] isa INS_IMEX
        (!inputs[:lvisc] || params.VT isa AV) || bad("INS_IMEX needs :visc_model => AV().")
    end
    return nothing
end
