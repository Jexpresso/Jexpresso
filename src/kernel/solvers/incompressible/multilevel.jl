#=============================================================================
 incompressible/multilevel.jl -- preconditioner of the pressure solve.

 One application is a symmetric V-cycle on two spaces:
   * all nodes: Chebyshev polynomial of the Jacobi-scaled operator, before and after;
   * the element vertices (linear elements): the matrix PᵀKP is assembled on rank 0 and
     treated with one V-cycle of smoothed-aggregation multigrid (InsAMG).
 The number of iterations then hardly depends on the number of elements. Rank 0 works
 on one unknown per element vertex, which limits how far this scales in parallel.

 The vertex matrix contains 1/ρ. It is kept until ρ has changed by 20 % somewhere.
=============================================================================#

#--- smoothed aggregation multigrid for a symmetric matrix, serial ---

struct InsAMGLevel
    A::SparseMatrixCSC{Float64,Int}
    P::SparseMatrixCSC{Float64,Int}
    x::Vector{Float64}
    b::Vector{Float64}
    r::Vector{Float64}
end
struct InsAMG
    levels::Vector{InsAMGLevel}
    last::Matrix{Float64}       # pseudo-inverse of the smallest matrix
end

# Group the unknowns: a strongly connected neighbourhood makes an aggregate.
function _ins_aggregate(A)
    n = size(A, 1); rows = rowvals(A); v = nonzeros(A)
    big = zeros(n)
    for j = 1:n, k in nzrange(A, j)
        rows[k] != j && (big[j] = max(big[j], -v[k]))
    end
    strong(k, j) = rows[k] != j && -v[k] > 0.25*min(big[j], big[rows[k]])
    agg = zeros(Int, n); na = 0
    for j = 1:n
        agg[j] == 0 && all(k -> !strong(k, j) || agg[rows[k]] == 0, nzrange(A, j)) || continue
        na += 1; agg[j] = na
        for k in nzrange(A, j)
            strong(k, j) && (agg[rows[k]] = na)
        end
    end
    first_pass = copy(agg)
    for j = 1:n                                  # leftovers join their strongest neighbour
        agg[j] == 0 || continue
        best = 0.0
        for k in nzrange(A, j)
            strong(k, j) && first_pass[rows[k]] > 0 && -v[k] > best && (best = -v[k]; agg[j] = first_pass[rows[k]])
        end
        agg[j] == 0 && (na += 1; agg[j] = na)
    end
    return agg, na
end

function InsAMG(A::SparseMatrixCSC{Float64,Int}; nmin = 200)
    levels = InsAMGLevel[]
    while size(A, 1) > nmin
        n = size(A, 1)
        agg, na = _ins_aggregate(A)
        na > 0.8n && break
        T = sparse(1:n, agg, 1.0, n, na)
        dinv = [d > 0 ? 1/d : 0.0 for d in diag(A)]
        x = [sin(1.0*i*i) for i = 1:n]; λ = 1.0
        for _ = 1:10
            x = dinv .* (A*x); λ = maximum(abs, x); x ./= λ
        end
        P = T - (4/3/(1.1λ))*(Diagonal(dinv)*(A*T))
        push!(levels, InsAMGLevel(A, P, zeros(n), zeros(n), zeros(n)))
        A = P'*(A*P)
        A = (A + A')/2
    end
    return InsAMG(levels, pinv(Symmetric(Matrix(A)); rtol = 1e-10))
end

function _ins_gs!(x, b, A, order)
    rows = rowvals(A); v = nonzeros(A)
    @inbounds for j in order
        s = b[j]; d = 0.0
        for k in nzrange(A, j)
            rows[k] == j ? (d = v[k]) : (s -= v[k]*x[rows[k]])
        end
        d > 0 && (x[j] = s/d)
    end
    return x
end

"One symmetric V-cycle, x ≈ A⁻¹ b."
function ins_amg_solve(m::InsAMG, b, l = 1)
    l > length(m.levels) && return m.last*b
    L = m.levels[l]; n = length(L.b)
    copyto!(L.b, b); fill!(L.x, 0.0)
    _ins_gs!(L.x, L.b, L.A, 1:n)
    mul!(L.r, L.A, L.x); @. L.r = L.b - L.r
    mul!(L.x, L.P, ins_amg_solve(m, L.P'*L.r, l+1), 1.0, 1.0)
    _ins_gs!(L.x, L.b, L.A, n:-1:1)
    return L.x
end

#--- the two-space cycle ---

mutable struct InsMultilevel
    degree::Int                 # of the Chebyshev polynomial
    ratio::Float64              # it acts on [λmax/ratio, λmax]
    λmax::Float64
    N::Matrix{Float64}          # (nq, 2^nd) vertex functions at the element nodes
    dN::Array{Float64,3}        # (nq, nd, 2^nd) their reference derivatives
    vid::Matrix{Int}            # (2^nd, nelem) vertex of the element -> local list, 0 at outlets
    share::Vector{Float64}      # 1/(number of elements, over all ranks, holding the node)
    counts::Vector{Int}         # rank 0: length of each rank's list
    gather::Vector{Int}         # rank 0: unknown of each entry of the joined lists
    nc::Int
    amg::Union{Nothing,InsAMG}  # rank 0
    start::Vector{Float64}      # rough field to start the power iteration
    ρinv::Vector{Float64}       # the density the vertex matrix was built with
    rc::Vector{Float64}
    r::Matrix{Float64}
    d::Matrix{Float64}
    Ad::Matrix{Float64}
end

function build_ins_multilevel(g::InsGeometry, bc::InsBC, mesh)
    nd, n, nq = g.nd, g.ngl, g.nq
    ξ = [-1.0; g.D[2:n, 2:n] \ (1 .+ g.D[2:n, 1])]      # element nodes: dξ/dξ = 1
    di = g.inner; comm = di.comm; rank = MPI.Comm_rank(comm)
    nv = 2^nd
    N = zeros(nq, nv); dN = zeros(nq, nd, nv)
    side(v, r) = (v-1) >> (r-1) & 1 == 1 ? 1.0 : -1.0
    for v = 1:nv, q = 1:nq
        f = ntuple(r -> (1 + side(v, r)*ξ[(q-1) ÷ n^(r-1) % n + 1])/2, nd)
        N[q, v] = prod(f)
        for r = 1:nd
            dN[q, r, v] = side(v, r)/2*prod(s -> s == r ? 1.0 : f[s], 1:nd)
        end
    end
    outlet = falses(g.npoin); outlet[bc.pnode] .= true
    gid(ip) = g.cache === nothing ? ip : Int(mesh.ip2gip[ip])
    list = Dict{Int,Int}(); ids = Int[]
    vid = zeros(Int, nv, g.nelem)
    for e = 1:g.nelem, v = 1:nv
        q  = 1 + sum(r -> side(v, r) > 0 ? (n-1)*n^(r-1) : 0, 1:nd)
        ip = g.conn[q, e]
        outlet[ip] && continue
        vid[v, e] = get!(list, gid(ip)) do
            push!(ids, gid(ip)); length(ids)
        end
    end
    cnt = zeros(g.npoin)
    for ip in g.conn
        cnt[ip] += 1
    end
    ins_dss!(cnt, g)
    counts, gather, nc = Int[], Int[], 0
    if di.parallel
        c = MPI.Gather(length(ids), comm; root = 0)
        all_ = rank == 0 ? MPI.VBuffer(zeros(Int, sum(c)), c) : nothing
        MPI.Gatherv!(ids, all_, comm; root = 0)
        rank == 0 && (counts = Vector{Int}(c); ids = all_.data)
    else
        counts = [length(ids)]
    end
    if rank == 0
        num = Dict{Int,Int}()
        gather = [get!(() -> length(num)+1, num, i) for i in ids]
        nc = length(num)
    end
    z() = zeros(g.npoin, 1)
    return InsMultilevel(2 + n ÷ 3, 4.0*(n-1), 0.0, N, dN, vid, [c > 0 ? 1/c : 0.0 for c in cnt],
                         counts, gather, nc, nothing, [sin(1.0*gid(ip)^2) for ip = 1:g.npoin], zeros(g.npoin), zeros(length(list)), z(), z(), z())
end

# Sum over the ranks' lists on rank 0, and back
function _ins_to_root(ml, x, di)
    di.parallel || return x
    root = MPI.Comm_rank(di.comm) == 0
    buf = root ? MPI.VBuffer(zeros(sum(ml.counts)), ml.counts) : nothing
    MPI.Gatherv!(x, buf, di.comm; root = 0)
    return root ? buf.data : x
end

function ins_build_vertex_matrix!(ml::InsMultilevel, ρinv, g::InsGeometry)
    nd, nv, di = g.nd, 2^g.nd, g.inner
    copyto!(ml.ρinv, ρinv)
    I_, J_, V_ = Int[], Int[], Float64[]
    G = zeros(nd, nv)
    Ke = zeros(nv, nv)
    for e = 1:g.nelem
        fill!(Ke, 0.0)
        @inbounds for q = 1:g.nq
            for v = 1:nv, d = 1:nd
                t = 0.0
                for r = 1:nd
                    t += g.dr[d, r, q, e]*ml.dN[q, r, v]
                end
                G[d, v] = t
            end
            a = g.wJ[q, e]*ρinv[g.conn[q, e]]
            for v = 1:nv, w = 1:nv, d = 1:nd
                Ke[w, v] += a*G[d, w]*G[d, v]
            end
        end
        for v = 1:nv, w = 1:nv
            ml.vid[v, e] > 0 && ml.vid[w, e] > 0 || continue
            push!(I_, ml.vid[w, e]); push!(J_, ml.vid[v, e]); push!(V_, Ke[w, v])
        end
    end
    nl = length(ml.rc)
    I_, J_, V_ = findnz(sparse(I_, J_, V_, nl, nl))
    if di.parallel
        comm = di.comm; root = MPI.Comm_rank(comm) == 0
        c = MPI.Gather(length(V_), comm; root = 0)
        join(x) = (b = root ? MPI.VBuffer(zeros(eltype(x), sum(c)), c) : nothing;
                   MPI.Gatherv!(x, b, comm; root = 0); root ? b.data : x)
        I_, J_, V_ = join(I_), join(J_), join(V_)
        if root
            k = 0; shift = 0
            for r in eachindex(c)
                for _ = 1:c[r]
                    k += 1; I_[k] += shift; J_[k] += shift
                end
                shift += ml.counts[r]
            end
        else
            return ml
        end
    end
    # entries with the same pair of unknowns are summed
    A = sparse(ml.gather[I_], ml.gather[J_], V_, ml.nc, ml.nc)
    ml.amg = InsAMG((A + A')/2)
    return ml
end

"P (PᵀKP)⁻¹ Pᵀ r, the correction on the element vertices, in ml.d."
function ins_vertex_correction!(z, r, ml::InsMultilevel, g::InsGeometry)
    nv, di = 2^g.nd, g.inner
    rc = fill!(ml.rc, 0.0)
    @inbounds for e = 1:g.nelem, v = 1:nv
        k = ml.vid[v, e]
        k > 0 || continue
        t = 0.0
        for q = 1:g.nq
            ip = g.conn[q, e]
            t += ml.N[q, v]*ml.share[ip]*r[ip, 1]
        end
        rc[k] += t
    end
    all_ = _ins_to_root(ml, rc, di)
    if !di.parallel || MPI.Comm_rank(di.comm) == 0
        b = zeros(ml.nc)
        for (k, i) in enumerate(ml.gather)
            b[i] += all_[k]
        end
        x = ins_amg_solve(ml.amg, b)
        for (k, i) in enumerate(ml.gather)
            all_[k] = x[i]
        end
        di.parallel && MPI.Scatterv!(MPI.VBuffer(all_, ml.counts), rc, di.comm; root = 0)
    else
        MPI.Scatterv!(nothing, rc, di.comm; root = 0)
    end
    d = fill!(ml.d, 0.0)
    @inbounds for e = 1:g.nelem, q = 1:g.nq
        t = 0.0
        for v = 1:nv
            k = ml.vid[v, e]
            k > 0 && (t += ml.N[q, v]*rc[k])
        end
        d[g.conn[q, e], 1] = t              # the same from every element
    end
    return d
end

# x += (polynomial in D⁻¹A) D⁻¹ r, and r <- r - A(change of x) if `update`
function ins_chebyshev!(x, r, ml::InsMultilevel, A!, dinv, update::Bool)
    d, Ad = ml.d, ml.Ad
    b = ml.λmax; a = b/ml.ratio
    θ, δ = (b + a)/2, (b - a)/2
    σ = θ/δ; ρ = 1/σ
    @. d = dinv*r/θ
    for k = 1:ml.degree
        @. x += d
        k == ml.degree && !update && break
        A!(Ad, d)
        @. r -= Ad
        k == ml.degree && break
        ρn = 1/(2σ - ρ)
        @. d = ρn*ρ*d + 2ρn/δ*dinv*r
        ρ = ρn
    end
    return x
end

# Vertex matrix and spectral bound for the current density, when it has moved enough
function ins_update_multilevel!(ml::InsMultilevel, A!, dinv, ρinv, g::InsGeometry)
    change = 0.0
    @inbounds for ip = 1:g.npoin
        g.M[ip] > 0 && (change = max(change, ml.ρinv[ip] > 0 ? abs(ρinv[ip]/ml.ρinv[ip] - 1) : Inf))
    end
    ins_max(g.inner, change) > 0.2 || return ml
    ins_build_vertex_matrix!(ml, ρinv, g)
    # largest eigenvalue of D⁻¹A by power iteration
    d, Ad = ml.d, ml.Ad
    @views @. d[:, 1] = dinv*ml.start
    for _ = 1:15
        nrm = ins_norm(g.inner, d)
        d ./= nrm
        A!(Ad, d)
        @. d = dinv*Ad
        ml.λmax = ins_norm(g.inner, d)
    end
    ml.λmax *= 1.2
    return ml
end

"z = B r, the preconditioner."
function ins_multilevel!(z, r0, ml::InsMultilevel, A!, dinv, onep, g::InsGeometry)
    r = ml.r
    copyto!(r, r0); fill!(z, 0.0)
    ins_chebyshev!(z, r, ml, A!, dinv, true)
    d = ins_vertex_correction!(z, r, ml, g)
    @. d *= onep
    @. z += d
    A!(ml.Ad, d)
    @. r -= ml.Ad
    ins_chebyshev!(z, r, ml, A!, dinv, false)
    return z
end
