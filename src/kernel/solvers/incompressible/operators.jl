#=============================================================================
 incompressible/operators.jl -- matrix-free spectral-element operators for the
 pressure solve (projection.jl) and the implicit viscosity (integrator.jl), in 1D, 2D and 3D.

 One set of kernels serves the three dimensions. The nodes of an element are
 numbered lexicographically, q = i + (j-1)*ngl + (k-1)*ngl^2, so a derivative
 along reference direction r is a loop of stride ngl^(r-1) whatever the
 dimension. Quadrature is collocated with the LGL nodes (Inexact()).

 Two kinds of nodal vectors:
   * a FIELD holds point values; every copy of a node (MPI, periodic) agrees;
   * a RESIDUAL holds integrals against the test functions. After ins_dss!
     every copy holds the fully assembled value.
 The inner product <x,y> weights a node by 1/(number of copies), see
 DistributedInner in hevi/krylov.jl.
=============================================================================#

struct InsGeometry
    nd::Int                     # space dimensions
    ngl::Int
    nq::Int                     # nodes per element, ngl^nd
    nelem::Int
    npoin::Int
    conn::Matrix{Int}           # (nq, nelem)
    D::Matrix{Float64}          # D[i,m]  = dψ_m/dξ (ξ_i)
    Dt::Matrix{Float64}         # transpose
    dr::Array{Float64,4}        # dr[d,r,q,e] = ∂ξ_r/∂x_d
    wJ::Matrix{Float64}         # quadrature weight * Jacobian, (q,e)
    M::Vector{Float64}          # assembled diagonal mass
    Minv::Vector{Float64}       # 0 at nodes that belong to no element
    cache::Any                  # AssemblerCache, or nothing in 1D
    inner::DistributedInner
end

function build_ins_geometry(mesh, metrics, dψ, ω, nd::Int, neqs::Int, comm)
    ngl = Int(mesh.ngl); nelem = Int(mesh.nelem); npoin = Int(mesh.npoin)
    nq  = ngl^nd
    n2  = nd >= 2 ? ngl : 1
    n3  = nd >= 3 ? ngl : 1

    met = nd == 1 ? ((metrics.dξdx,),) :
          nd == 2 ? ((metrics.dξdx, metrics.dηdx), (metrics.dξdy, metrics.dηdy)) :
                    ((metrics.dξdx, metrics.dηdx, metrics.dζdx),
                     (metrics.dξdy, metrics.dηdy, metrics.dζdy),
                     (metrics.dξdz, metrics.dηdz, metrics.dζdz))

    conn = zeros(Int, nq, nelem)
    dr   = zeros(nd, nd, nq, nelem)
    wJ   = zeros(nq, nelem)
    for e = 1:nelem, k = 1:n3, j = 1:n2, i = 1:ngl
        q = i + (j-1)*ngl + (k-1)*ngl^2
        conn[q, e] = mesh.connijk[e, i, j, k]
        w = ω[i] * (nd >= 2 ? ω[j] : 1.0) * (nd >= 3 ? ω[k] : 1.0)
        wJ[q, e] = w * metrics.Je[e, i, j, k]
        for r = 1:nd, d = 1:nd
            dr[d, r, q, e] = met[d][r][e, i, j, k]
        end
    end
    Dt = Matrix{Float64}(dψ[1:ngl, 1:ngl])

    # as wide as the widest exchange below
    cache = setup_assembler(mesh.SD, zeros(npoin, max(nd+1, neqs)), mesh.ip2gip, mesh.gip2owner)
    inner = build_distributed_inner(cache, npoin, comm)

    M = zeros(npoin)
    for e = 1:nelem, q = 1:nq
        M[conn[q, e]] += wJ[q, e]
    end
    cache === nothing || assemble_mpi!(M, cache)
    Minv = [m > 0 ? 1/m : 0.0 for m in M]

    return InsGeometry(nd, ngl, nq, nelem, npoin, conn, permutedims(Dt), Dt, dr, wJ,
                       M, Minv, cache, inner)
end

ins_dss!(R, g::InsGeometry) = (g.cache === nothing || assemble_mpi!(R, g.cache); R)

# Element scratch.
struct InsWork
    ue::Vector{Float64}
    ge::Matrix{Float64}         # (nq, nd) reference derivatives
    fe::Matrix{Float64}         # (nq, nd) reference fluxes
    re::Vector{Float64}
end
InsWork(g::InsGeometry) = InsWork(zeros(g.nq), zeros(g.nq, g.nd), zeros(g.nq, g.nd), zeros(g.nq))

# out[:, col] = (or +=) A applied to `in` along the direction of the given stride.
@inline function _ins_deriv!(out, col, A, in, incol, n, stride, nq, add::Bool)
    @inbounds for block = 0:(nq ÷ (stride*n) - 1), s = 1:stride
        b = block*stride*n + s
        for i = 1:n
            acc = 0.0
            @simd for m = 1:n
                acc += A[i, m] * in[b + (m-1)*stride, incol]
            end
            ip = b + (i-1)*stride
            out[ip, col] = add ? out[ip, col] + acc : acc
        end
    end
    return nothing
end

"""
    ins_stiffness!(Y, X, coef, g, w)

`Y[:,c] = ∫ coef ∇X_c · ∇ψ`, i.e. the weak form of `-∇·(coef ∇X_c)`, one column at
a time. `coef` is a nodal field, so variable viscosity and variable 1/ρ need nothing
else. Assembled on return.
"""
function ins_stiffness!(Y, X, coef::Vector{Float64}, g::InsGeometry, w::InsWork)
    nd, n, nq = g.nd, g.ngl, g.nq
    ue, ge, fe, re = w.ue, w.ge, w.fe, w.re
    dr = g.dr
    fill!(Y, 0.0)
    @inbounds for c = 1:size(X, 2), e = 1:g.nelem
        for q = 1:nq
            ue[q] = X[g.conn[q, e], c]
        end
        for r = 1:nd
            _ins_deriv!(ge, r, g.D, ue, 1, n, n^(r-1), nq, false)
        end
        for q = 1:nq
            a = g.wJ[q, e] * coef[g.conn[q, e]]
            for r = 1:nd
                fe[q, r] = 0.0
            end
            for d = 1:nd
                gd = 0.0
                for r = 1:nd
                    gd += dr[d, r, q, e] * ge[q, r]
                end
                for r = 1:nd
                    fe[q, r] += a * gd * dr[d, r, q, e]
                end
            end
        end
        fill!(re, 0.0)
        for r = 1:nd
            _ins_deriv!(re, 1, g.Dt, fe, r, n, n^(r-1), nq, true)
        end
        for q = 1:nq
            Y[g.conn[q, e], c] += re[q]
        end
    end
    return ins_dss!(Y, g)
end

"""
    ins_stiffness_diag(coef, g) -> Vector

Assembled diagonal of `ins_stiffness!`, for the Jacobi preconditioner.
"""
function ins_stiffness_diag(coef::Vector{Float64}, g::InsGeometry)
    nd, n, nq = g.nd, g.ngl, g.nq
    diagK = zeros(g.npoin)
    grs(q, e, r, s) = begin
        t = 0.0
        for d = 1:nd
            t += g.dr[d, r, q, e] * g.dr[d, s, q, e]
        end
        t * g.wJ[q, e] * coef[g.conn[q, e]]
    end
    for e = 1:g.nelem, q = 1:nq
        v = 0.0
        for r = 1:nd
            st = n^(r-1)
            ir = (q-1) ÷ st % n + 1
            for m = 1:n
                v += g.D[m, ir]^2 * grs(q + (m - ir)*st, e, r, r)
            end
            for s = 1:nd
                s == r && continue
                is = (q-1) ÷ n^(s-1) % n + 1
                v += g.D[ir, ir] * g.D[is, is] * grs(q, e, r, s)
            end
        end
        diagK[g.conn[q, e]] += v
    end
    return ins_dss!(diagK, g)
end

"""
    ins_gradient!(G, p, g, w)

Residual form of the gradient, `G[:,d] = ∫ ψ ∂p/∂x_d`. Assembled.
"""
function ins_gradient!(G, p, g::InsGeometry, w::InsWork)
    nd, n, nq = g.nd, g.ngl, g.nq
    fill!(G, 0.0)
    @inbounds for e = 1:g.nelem
        for q = 1:nq
            w.ue[q] = p[g.conn[q, e]]
        end
        for r = 1:nd
            _ins_deriv!(w.ge, r, g.D, w.ue, 1, n, n^(r-1), nq, false)
        end
        for d = 1:nd, q = 1:nq
            gd = 0.0
            for r = 1:nd
                gd += g.dr[d, r, q, e] * w.ge[q, r]
            end
            G[g.conn[q, e], d] += g.wJ[q, e] * gd
        end
    end
    return ins_dss!(G, g)
end

"""
    ins_divergence!(dv, U, g, w)

Residual form of the divergence, `dv = ∫ ψ ∇·U`. Assembled.
"""
function ins_divergence!(dv, U, g::InsGeometry, w::InsWork)
    nd, n, nq = g.nd, g.ngl, g.nq
    fill!(dv, 0.0)
    @inbounds for e = 1:g.nelem, d = 1:nd
        for q = 1:nq
            w.ue[q] = U[g.conn[q, e], d]
        end
        for r = 1:nd
            _ins_deriv!(w.ge, r, g.D, w.ue, 1, n, n^(r-1), nq, false)
        end
        for q = 1:nq
            t = 0.0
            for r = 1:nd
                t += g.dr[d, r, q, e] * w.ge[q, r]
            end
            dv[g.conn[q, e]] += g.wJ[q, e] * t
        end
    end
    return ins_dss!(dv, g)
end

"""
    ins_skew_correction!(R, q, ρinv, neqs, g, w)

`R[:,k] = 1/2 ∫ ψ [∇·(mφ) - m·∇φ]` for the equations k+1 = 2:neqs, with m the momentum and
φ = q/ρ. Added to a tendency that contains -∇·(mφ), it makes the advection skew-symmetric
(see ins_skew_rhs!). Assembled.
"""
function ins_skew_correction!(R, q, ρinv, neqs::Int, g::InsGeometry, w::InsWork)
    nd, n, nq = g.nd, g.ngl, g.nq
    ue, ge, re = w.ue, w.ge, w.re
    fill!(R, 0.0)
    @inbounds for e = 1:g.nelem, k = 1:neqs-1
        fill!(re, 0.0)
        for i = 1:nq
            ip = g.conn[i, e]
            ue[i] = q[ip, 1+k]*ρinv[ip]
        end
        for r = 1:nd
            _ins_deriv!(ge, r, g.D, ue, 1, n, n^(r-1), nq, false)
        end
        for d = 1:nd, i = 1:nq
            t = 0.0
            for r = 1:nd
                t += g.dr[d, r, i, e]*ge[i, r]
            end
            re[i] -= q[g.conn[i, e], 1+d]*t
        end
        for d = 1:nd
            for i = 1:nq
                ip = g.conn[i, e]
                ue[i] = q[ip, 1+d]*q[ip, 1+k]*ρinv[ip]
            end
            for r = 1:nd
                _ins_deriv!(ge, r, g.D, ue, 1, n, n^(r-1), nq, false)
                for i = 1:nq
                    re[i] += g.dr[d, r, i, e]*ge[i, r]
                end
            end
        end
        for i = 1:nq
            R[g.conn[i, e], k] += 0.5*g.wJ[i, e]*re[i]
        end
    end
    return ins_dss!(R, g)
end

#-----------------------------------------------------------------------------
# Preconditioned conjugate gradients.
#-----------------------------------------------------------------------------

# Global <X,Y>, reduced to one rank and broadcast: MPI does not promise that an
# Allreduce of floats returns the same bits on every rank, and ranks that disagree
# on an iteration's exit test deadlock in the next halo exchange.
function ins_dot(di::DistributedInner, X, Y)
    s = 0.0
    @inbounds for q = 1:size(X, 2)
        @simd for ip = 1:size(X, 1)
            s += di.w[ip] * X[ip, q] * Y[ip, q]
        end
    end
    di.parallel || return s
    r = MPI.Reduce(s, MPI.SUM, di.comm; root = 0)
    return MPI.bcast(r, 0, di.comm)::Float64
end
ins_norm(di, X) = sqrt(max(ins_dot(di, X, X), 0.0))

function ins_max(di::DistributedInner, v::Float64)
    di.parallel || return v
    return MPI.bcast(MPI.Reduce(v, MPI.MAX, di.comm; root = 0), 0, di.comm)::Float64
end

mutable struct InsCG
    r::Matrix{Float64}
    z::Matrix{Float64}
    p::Matrix{Float64}
    Ap::Matrix{Float64}
    maxiter::Int
    rtol::Float64
    iters::Int                  # last solve
    total::Int
    nsolve::Int
    nfail::Int                  # solves that hit maxiter
end
InsCG(np, nc, maxiter, rtol) = InsCG(zeros(np, nc), zeros(np, nc), zeros(np, nc), zeros(np, nc),
                                     maxiter, rtol, 0, 0, 0, 0)

ins_precondition!(z, dinv::Vector{Float64}, r) = (@. z = dinv*r; z)
ins_precondition!(z, prec, r) = prec(z, r)

"""
    ins_pcg!(x, cg, A!, project!, prec, di; bnorm, atol)

Solve `A x = b` on the subspace selected by the symmetric projector `project!`,
starting from `x`. On entry `cg.r = b - A x`; `bnorm` is the norm of b that the
relative tolerance refers to. `prec` is the preconditioner: the inverse diagonal of A,
or a function `prec(z, r)`.
"""
function ins_pcg!(x, cg::InsCG, A!, project!, prec, di::DistributedInner;
                  bnorm::Float64, atol::Float64)
    r, z, p, Ap = cg.r, cg.z, cg.p, cg.Ap
    tol = max(cg.rtol * bnorm, atol)
    cg.nsolve += 1
    project!(r)
    res = ins_norm(di, r)
    isfinite(res) || error("Incompressible solver: non-finite residual; the run is unstable ",
                           "(reduce :Δt, see the CFL printed above).")
    it = 0
    ρold = 1.0
    while res > tol && it < cg.maxiter
        it += 1
        ins_precondition!(z, prec, r)
        project!(z)
        ρ = ins_dot(di, r, z)
        β = it == 1 ? 0.0 : ρ/ρold
        @. p = z + β*p
        A!(Ap, p)
        project!(Ap)
        pAp = ins_dot(di, p, Ap)
        pAp > 0 || break
        α = ρ/pAp
        @. x += α*p
        @. r -= α*Ap
        ρold = ρ
        res = ins_norm(di, r)
    end
    cg.iters = it
    cg.total += it
    res > tol && (cg.nfail += 1)
    return res
end
