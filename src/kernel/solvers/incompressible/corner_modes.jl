#=============================================================================
 incompressible/corner_modes.jl -- pressure modes the velocity cannot see.

 Where two boundaries with prescribed velocity meet (a corner in 2D, an edge or a
 vertex in 3D), the gradient of the nodal basis function of the meeting point is
 zero at every node whose velocity is free: along the element lines through that
 point all velocities are prescribed. With velocity and pressure in the same
 polynomial space this has two consequences:
   * the pressure there does not act on the flow, so nothing determines it;
   * its equation, ∫ψ ∇·u = 0, contains boundary data only. If the data jump at the
     corner (a driven lid), it cannot be satisfied: the projection then adds the
     same source at every step, the pressure drifts without bound, and the
     neighbouring velocities absorb part of it.

 These modes are removed from the pressure space. The value at such a node is
 slaved to its neighbours by bilinear extrapolation, p(1,1) = p(2,1) + p(1,2) -
 p(2,2), applied recursively at a 3D vertex. With E the map from the remaining
 nodes to all of them, the pressure equation becomes EᵀKE φ = Eᵀb. The
 coefficients add up to 1, so constants stay in the space and Eᵀ preserves the
 sum of the equations, i.e. global mass conservation.
=============================================================================#

struct InsCornerModes
    any::Bool                   # over all ranks
    slave::Vector{Int}          # one entry per (element, slaved node)
    ptr::Vector{Int}
    master::Vector{Int}
    coef::Vector{Float64}
    share::Vector{Float64}      # 1/(number of elements, over all ranks, holding the node)
    isslave::BitVector          # (npoin)
    Z::Matrix{Float64}          # (npoin, 1)
end

function build_corner_modes(g::InsGeometry, bc::InsBC)
    nd, n, nq = g.nd, g.ngl, g.nq
    idx(q, r) = (q-1) ÷ n^(r-1) % n + 1

    # P*v = 0: a velocity along v at node ip is entirely prescribed
    kP = zeros(Int, g.npoin)
    for (k, ip) in enumerate(bc.node)
        kP[ip] = k
    end
    function prescribed(ip, e, q, r)
        kP[ip] == 0 && return false
        P  = reshape(@view(bc.P[:, kP[ip]]), nd, nd)
        v  = @view g.dr[:, r, q, e]
        return maximum(abs, P*v) <= 1e-10*maximum(abs, v)
    end

    visible = zeros(g.npoin)    # number of (element, line, node) through which the mode acts
    count_  = zeros(g.npoin)
    for e = 1:g.nelem, q = 1:nq
        ip = g.conn[q, e]
        count_[ip] += 1
        kP[ip] == 0 && (visible[ip] += 1; continue)
        for r = 1:nd, m = 1:n
            qm = q + (m - idx(q, r))*n^(r-1)
            prescribed(g.conn[qm, e], e, qm, r) || (visible[ip] += 1; break)
        end
    end
    ins_dss!(visible, g); ins_dss!(count_, g)
    isslave = BitVector(count_ .> 0 .&& visible .== 0)
    isslave[bc.pnode] .= false

    slave = Int[]; ptr = [1]; master = Int[]; coef = Float64[]
    for e = 1:g.nelem, q = 1:nq
        isslave[g.conn[q, e]] || continue
        w = Dict(q => 1.0)
        for level = 1:nd+1
            todo = [k for k in keys(w) if isslave[g.conn[k, e]]]
            isempty(todo) && break
            level > nd && error("Incompressible solver: cannot separate the corner pressure modes on ",
                                "this mesh; use :nop >= 2 and at least one free node per element.")
            for k in todo
                a = pop!(w, k)
                atend = [r for r = 1:nd if idx(k, r) in (1, n)]
                inward(r) = (idx(k, r) == 1 ? 1 : -1)*n^(r-1)
                # the two directions across the edge; along it the next node is slaved too
                pair = nothing
                for (r, s) in ((1,2), (1,3), (2,3))
                    (r in atend && s in atend) || continue
                    t = nd == 3 ? 6 - r - s : 0
                    if t == 0 || !(t in atend) || isslave[g.conn[k + inward(t), e]]
                        pair = (r, s); break
                    end
                end
                pair === nothing && error("Incompressible solver: unexpected corner pressure mode.")
                dr, ds = inward(pair[1]), inward(pair[2])
                for (kk, c) in ((k+dr, a), (k+ds, a), (k+dr+ds, -a))
                    w[kk] = get(w, kk, 0.0) + c
                end
            end
        end
        push!(slave, g.conn[q, e])
        for (k, c) in sort!(collect(w))
            c == 0 && continue
            push!(master, g.conn[k, e]); push!(coef, c)
        end
        push!(ptr, length(master)+1)
    end
    anyslave = ins_max(g.inner, isempty(slave) ? 0.0 : 1.0) > 0
    return InsCornerModes(anyslave, slave, ptr, master, coef,
                          [1/count_[ip] for ip in slave], isslave, zeros(g.npoin, 1))
end

"x <- E x: set the slaved values of a field from the others."
function ins_corner_fill!(x, cm::InsCornerModes)
    @inbounds for k in eachindex(cm.slave)
        t = 0.0
        for j = cm.ptr[k]:cm.ptr[k+1]-1
            t += cm.coef[j]*x[cm.master[j], 1]
        end
        x[cm.slave[k], 1] = t
    end
    return x
end

"r <- Eᵀ r: hand the slaved entries of an assembled residual to the others."
function ins_corner_gather!(r, cm::InsCornerModes, g::InsGeometry)
    cm.any || return r
    Z = cm.Z
    fill!(Z, 0.0)
    @inbounds for k in eachindex(cm.slave)
        a = r[cm.slave[k], 1]*cm.share[k]
        for j = cm.ptr[k]:cm.ptr[k+1]-1
            Z[cm.master[j], 1] += cm.coef[j]*a
        end
    end
    ins_dss!(Z, g)
    @inbounds for ip = 1:g.npoin
        r[ip, 1] = cm.isslave[ip] ? 0.0 : r[ip, 1] + Z[ip, 1]
    end
    return r
end
