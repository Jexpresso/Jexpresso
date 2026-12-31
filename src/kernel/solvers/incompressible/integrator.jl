#=============================================================================
 incompressible/integrator.jl -- INS_IMEX: explicit advection and sources through rhs!,
 implicit viscosity, one pressure solve per step.

   :ode_solver => INS_IMEX(:BDF2)    BDF2 with extrapolated explicit terms (default)
   :ode_solver => INS_IMEX(:CNAB3)   Crank-Nicolson + Adams-Bashforth 3; smaller error on smooth
                                     flows, but it hardly damps the oscillations left by an
                                     impulsive start

 With E = rhs! without viscosity and pressure, and θ the implicit weight (1/2 or 1),
   1. (aρ/Δt - θ∇·μ∇) u* = history/Δt + E_ext - ∇pⁿ + (1-θ)∇·μ∇uⁿ
   2. ∇·(1/ρ ∇φ) = a/Δt ∇·u*
   3. u = u* - Δt/(aρ) ∇φ,    p = pⁿ + φ - θμ ∇·u*
 (rotational incremental pressure correction: Guermond, Minev & Shen, CMAME 195, 2006).
 The explicit terms use three past values. With two, both schemes amplify pure advection at any
 step (by 0.7 % per step at Δt|λ| = 0.3) and runs at high Reynolds number blow up. With three
 they are stable up to Δt|λ| = 0.68 (BDF2) and 0.73 (CNAB3). The order in time stays 2.
 Coefficients are those of a variable step, since the integrator shortens steps to land on
 output times. The first step is backward Euler,
 and so is one more than twice as long as the step before it. μ comes from :μ, one value for
 all momentum components and one for each equation after them.
=============================================================================#

struct INS_IMEX <: _ODEC.OrdinaryDiffEqAlgorithm
    scheme::Symbol
    function INS_IMEX(scheme::Symbol = :BDF2)
        scheme in (:CNAB3, :BDF2) || error("INS_IMEX: unknown scheme :$scheme (use :CNAB3 or :BDF2)")
        return new(scheme)
    end
end
Base.show(io::IO, a::INS_IMEX) = print(io, "INS_IMEX(:", a.scheme, ")")

_ODEC.alg_order(::INS_IMEX)        = 2
_ODEC.isfsal(::INS_IMEX)           = false
_ODEC.isadaptive(::INS_IMEX)       = false
_ODEC.alg_extrapolates(::INS_IMEX) = false

mutable struct INS_IMEX_Cache{uType, rateType} <: _ODEC.OrdinaryDiffEqMutableCache
    u::uType
    uprev::uType
    scheme::Symbol
    E::rateType                 # explicit tendency at n, n-1 and n-2
    Eo::rateType
    Eoo::rateType
    uo::uType                   # state at n-1
    k::rateType
    fsalfirst::rateType
    dto::Float64                # the last two steps; 0 while there are none
    dtoo::Float64
end
_ODEC.get_fsalfirstlast(c::INS_IMEX_Cache, u) = (c.fsalfirst, c.k)
_ODEC.full_cache(c::INS_IMEX_Cache) = (c.u, c.uprev, c.E, c.Eo, c.Eoo, c.uo, c.k, c.fsalfirst)

function _ODEC.alg_cache(alg::INS_IMEX, u, rate_prototype, ::Type{uEltypeNoUnits},
                         ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                         uprev, uprev2, f, t, dt, reltol, p, calck,
                         ::Val{true}, args...) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    z() = zero(rate_prototype)
    INS_IMEX_Cache(u, uprev, alg.scheme, z(), z(), z(), zero(u), z(), z(), 0.0, 0.0)
end
function _ODEC.alg_cache(alg::INS_IMEX, u, rate_prototype, ::Type{uEltypeNoUnits},
                         ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
                         uprev, uprev2, f, t, dt, reltol, p, calck,
                         ::Val{false}, args...) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    error("INS_IMEX is an in-place integrator; it has no out-of-place cache.")
end

function _ODEC.initialize!(integrator, cache::INS_IMEX_Cache)
    integrator.kshortsize = 2
    resize!(integrator.k, 2)
    integrator.k[1] = cache.fsalfirst
    integrator.k[2] = cache.k
    hasproperty(integrator.p, :ins) || error("INS_IMEX needs :lincompressible => true.")
    cache.dto = cache.dtoo = 0.0
    # The first step finds the pressure from p = 0. Solving for the pressure of the initial
    # state instead is worse: when a flow is set in motion impulsively its tendency is
    # discontinuous, and leaves an oscillation in p that the scheme takes very long to remove.
    s = integrator.p.ins
    fill!(s.p, 0.0)
    s.own_p = true
    return nothing
end

function _ODEC.perform_step!(integrator, cache::INS_IMEX_Cache, repeat_step = false)
    p = integrator.p
    s = p.ins
    # time_loop! rounds Δt to Float32, so the steps miss the output times by ~1e-9 and a
    # sliver step follows. It says nothing about the slope: move along the last one and keep
    # the history, which would otherwise be divided by the sliver.
    if cache.dto > 0 && integrator.dt*s.γ < 1e-4
        r = integrator.dt/cache.dto
        @. integrator.u = integrator.uprev + r*(integrator.uprev - cache.uo)
        fill!(cache.k, 0)
        return nothing
    end
    cache.E, cache.Eo, cache.Eoo = cache.Eoo, cache.E, cache.Eo
    s.split = true
    try
        integrator.f(cache.E, integrator.uprev, p, integrator.t)
    finally
        s.split = false
    end
    integrator.stats.nf += 1
    _ins_imex_step!(integrator.u, integrator.uprev, cache, p, s, Float64(integrator.t), Float64(integrator.dt))
    @. cache.k = (integrator.u - integrator.uprev)/integrator.dt
    copyto!(cache.uo, integrator.uprev)
    cache.dto, cache.dtoo = integrator.dt, cache.dto
    return nothing
end

"""
Weights of the explicit terms at tⁿ, tⁿ - h1 and tⁿ - h1 - h2: a polynomial through them,
averaged over the step (Crank-Nicolson) or taken at its end (BDF2, where the mean of the linear
and the quadratic one damps resolved motion least). Linear while there are only two values, or
when the last two are too close together for the quadratic one.
"""
function ins_explicit_weights(cn::Bool, dt, h1, h2)
    m1, m2 = cn ? (dt/2, dt^2/3) : (dt, dt^2)
    lin = (1 + m1/h1, -m1/h1, 0.0)
    h2 < 0.5h1 && return lin
    e1 = -(m2 + (h1 + h2)*m1)/(h1*h2)
    e2 = (m2 + h1*m1)/((h1 + h2)*h2)
    return cn ? (1 - e1 - e2, e1, e2) : ((1 - e1 - e2 + lin[1])/2, (e1 + lin[2])/2, e2/2)
end

ins_viscosity(params) = params.inputs[:lvisc] == true ? Float64(params.visc_coeff[2]) : 0.0

"""
Equations after the momentum: their implicit diffusion ∇·(μ∇c) with c = q/ρ and one μ per
equation. On entry `u` holds the explicit part, on return the new state.
"""
function _ins_scalar_step!(u, un, ieq, ρ, cm, θ, params, s::InsSolver, tnew)
    μ = params.inputs[:lvisc] == true ? Float64(params.visc_coeff[ieq]) : 0.0
    g, w, di, np, M = s.g, s.w, s.g.inner, s.g.npoin, s.g.M
    k = (ieq-1)*np
    cg, x, B = s.cgs, s.φ, s.pf
    fixed = @view s.bc.fixed[:, ieq-1]
    coef = fill!(s.dv, μ)
    @inbounds for ip = 1:np
        cg.r[ip, 1] = cm*M[ip]*u[k + ip]
        x[ip, 1] = M[ip] > 0 ? un[k + ip]/un[ip] : 0.0
    end
    if θ < 1 && μ > 0
        ins_stiffness!(cg.Ap, x, coef, g, w)
        @. cg.r -= (1-θ)*cg.Ap
    end
    fill!(coef, θ*μ)
    q = params.uaux
    for m = 1:params.neqs
        @views q[:, m] .= u[(m-1)*np+1:m*np]
    end
    ins_bc_values!(B, s.bc, params.bc_cons, q, ρ, tnew, params, g, ieq:ieq)
    @views x[fixed, 1] .= B[fixed, 1]
    bn = ins_norm(di, cg.r)
    helmholtz!(Y, X) = (ins_stiffness!(Y, X, coef, g, w); @. Y += cm*ρ*M*X; Y)
    helmholtz!(cg.Ap, x)
    @. cg.r -= cg.Ap
    dK   = ins_stiffness_diag(coef, g)
    dinv = @. ifelse(M > 0, 1/(cm*ρ*M + dK), 0.0)
    ins_pcg!(x, cg, helmholtz!, X -> (@views X[fixed, 1] .= 0.0; X), dinv, di; bnorm = bn, atol = 1e-300)
    @views @. u[k+1:k+np] = ρ*x[:, 1]
    return nothing
end

function _ins_imex_step!(u, un, cache, params, s::InsSolver, t, dt)
    g, w, di, nd = s.g, s.w, s.g.inner, s.g.nd
    np, M = g.npoin, g.M
    E, Eo, Eoo, uo = cache.E, cache.Eo, cache.Eoo, cache.uo
    # u^{n+1}: a uⁿ⁺¹ = b0 uⁿ + b1 uⁿ⁻¹ + dt(e0 Eⁿ + e1 Eⁿ⁻¹ + e2 Eⁿ⁻² + ...)
    r = cache.dto > 0 ? dt/cache.dto : 0.0
    first = cache.dto == 0 || r > 2             # BDF2 is unstable for r > 2.4
    cn    = cache.scheme === :CNAB3
    a, b0, b1, θ = first ? (1.0, 1.0, 0.0, 1.0) :
                   cn    ? (1.0, 1.0, 0.0, 0.5) :
                           ((1 + 2r)/(1 + r), 1 + r, -r^2/(1 + r), 1.0)
    e0, e1, e2 = first ? (1.0, 0.0, 0.0) : ins_explicit_weights(cn, dt, cache.dto, cache.dtoo)
    μ = ins_viscosity(params)
    @inbounds for ip in eachindex(u)          # all equations
        u[ip] = (b0*un[ip] + b1*uo[ip] + dt*(e0*E[ip] + e1*Eo[ip] + e2*Eoo[ip]))/a
    end
    ρ = @view u[1:np]
    ins_update_density!(s, ρ)
    for ieq = nd+2:params.neqs
        _ins_scalar_step!(u, un, ieq, ρ, a/dt, θ, params, s, t + dt)
    end

    #--- 1. momentum ---
    U, Us, b = s.U, s.V, s.cgu.r
    @inbounds for c = 1:nd, ip = 1:np
        U[ip, c]  = un[c*np + ip]/(M[ip] > 0 ? un[ip] : 1.0)
        Us[ip, c] = U[ip, c]
        !first && M[ip] > 0 && (Us[ip, c] += r*(U[ip, c] - uo[c*np + ip]/uo[ip]))
        b[ip, c]  = a/dt*M[ip]*u[c*np + ip]
    end
    ins_gradient!(s.G, s.p, g, w)
    @. b -= s.G
    copyto!(s.pout, s.p)
    coef = fill!(s.dv, μ)
    if θ < 1 && μ > 0
        ins_stiffness!(s.cgu.Ap, U, coef, g, w)
        @. b -= (1-θ)*s.cgu.Ap
    end
    fill!(coef, θ*μ)
    # walls at t + dt
    q = params.uaux
    @inbounds for c = 1:nd, ip = 1:np
        q[ip, 1+c] = ρ[ip]*Us[ip, c]
    end
    @views q[:, 1] .= ρ
    ins_bc_velocity!(s.B, s.bc, params.bc_cons, q, ρ, t + dt, params, g)
    ins_project_bc!(Us, s.bc)
    @. Us += s.B
    cm = a/dt
    helmholtz!(Y, X) = (ins_stiffness!(Y, X, coef, g, w); @. Y += cm*ρ*M*X; Y)
    bn = ins_norm(di, b)
    helmholtz!(s.cgu.Ap, Us)
    @. b -= s.cgu.Ap
    dK   = ins_stiffness_diag(coef, g)
    dinv = @. ifelse(M > 0, 1/(cm*ρ*M + dK), 0.0)
    ins_pcg!(Us, s.cgu, helmholtz!, X -> ins_project_bc!(X, s.bc), dinv, di; bnorm = bn, atol = 1e-300)
    if params.inputs[:lfilter] == true
        # Here and not after the step: the pressure correction removes the divergence it makes.
        @inbounds for c = 1:nd, ip = 1:np
            u[c*np + ip] = ρ[ip]*Us[ip, c]
        end
        filter_step!(u, params, t + dt)
        ins_update_density!(s, ρ)
        @inbounds for c = 1:nd, ip = 1:np
            Us[ip, c] = u[c*np + ip]*s.ρinv[ip]
        end
        ins_project_bc!(Us, s.bc)
        @. Us += s.B
    end
    ins_check_flux!(s, Us, t + dt)

    #--- 2. pressure: in units of φ dt/a, so that the operator is the one of ins_poisson! ---
    ins_divergence!(s.dv, Us, g, w)
    scale = sqrt(ins_max(di, maximum(sum(abs2, Us; dims = 2))))
    φ = s.φ
    fill!(φ, 0.0)
    ins_poisson!(s, φ, scale)

    #--- 3. correction ---
    ins_gradient!(s.G, φ, g, w)
    @. s.G *= s.ρinv*g.Minv
    ins_project_bc!(s.G, s.bc)
    @inbounds for c = 1:nd, ip = 1:np
        u[c*np + ip] = ρ[ip]*(Us[ip, c] - s.G[ip, c])
    end
    @views @. s.p += cm*φ[:, 1] - θ*μ*g.Minv*s.dv
    s.p[s.bc.pnode] .= s.bc.pval
    s.cm.any && ins_corner_fill!(s.p, s.cm)
    ins_fix_constant!(s.p, s)
    # Crank-Nicolson's pressure is the one of the middle of the step: extrapolate it to the end
    if θ < 1
        @. s.pout = s.p + 0.5*(s.p - s.pout)
    else
        copyto!(s.pout, s.p)
    end
    return nothing
end
