#==============================================================================
 Laguerre semi-infinite layer, 2D: nodes, connectivity and global ids.

 One semi-infinite element is built on every boundary edge tagged "Laguerre".
 Each node of such an edge (the base node) carries a column of ngr-1 new
 nodes, at

     x_j = x_base + ξ_j * (n_x * fx, n_y * fy),   j = 2..ngr,

 with ξ_j the Gauss-Laguerre-Radau nodes, n the outward unit normal of the
 face and fx, fy = :xfac_laguerre, :yfac_laguerre (divided by xscale/2,
 yscale/2 when those are not 1, since the coordinates are scaled afterwards).

 * Every element is right-handed (Je > 0): ξ along the edge, η along n.
 * Columns are keyed by their base node and face normal: two edges of the same
   face sharing a base node share its column.
 * Several faces: where two Laguerre faces meet, at a convex corner with
   outward normals n_A, n_B, the corner node carries one column per face, and
   a corner element (ngr x ngr nodes, Laguerre in both directions) fills the
   wedge between them:

     x_ij = x_corner + ξ_i (n_A,x fx, n_A,y fy) + ξ_j (n_B,x fx, n_B,y fy),

   its edges j = 1 and i = 1 being the columns of A and B (connijk_lag_corner).
 * Global ids: the columns of all ranks are ordered by (gid of the base node,
   angle of the normal), and column c gets

     gid = gnpoin + (c - 1)*(ngr-1) + (j-1),

   followed by the interior nodes of the corner elements, (ngr-1)^2 each, in
   the order of their corner gids. On a single face c is the rank of the base
   gid among all bases. This depends on nothing but the base nodes' own
   global ids and the face normals, so it holds for any orientation, edge
   length and position of the faces (also after AMR, where the edges of a
   face have different lengths), and a column or corner shared by two ranks
   gets the same ids on both.

 Used by the mesh builder (mesh.jl), which also rebuilds the mesh after AMR.
==============================================================================#

"""
    build_laguerre_layer_2D(xb, yb, mesh, inputs, comm)

Layer nodes on the "Laguerre" boundary edges of a 2D mesh whose finite-element
nodes have coordinates `xb`, `yb` (length >= mesh.npoin). Returns a NamedTuple:
`connijk_lag` (nelem_semi_inf, ngl, ngr, 1) and `connijk_lag_corner`
(nelem_corner, ngr, ngr), `x`, `y` and `ip2gip` extended to the new nodes,
`npoin` (finite + layer), `nelem_semi_inf`, `nelem_corner`, `ncol_global` and
`ncorner_global` (numbers of columns and corner elements over all ranks).
Collective: call it on every rank of `comm`.
"""
function build_laguerre_layer_2D(xb, yb, mesh, inputs, comm)
    ngl, ngr, npoin = Int(mesh.ngl), Int(mesh.ngr), Int(mesh.npoin)
    gr = basis_structs_ξ_ω!(LGR(), ngr - 1, inputs[:laguerre_beta], CPU())
    ξ  = Array(gr.ξ)
    fx = inputs[:xscale] == 1.0 ? inputs[:xfac_laguerre] : inputs[:xfac_laguerre]/(inputs[:xscale]*0.5)
    fy = inputs[:yscale] == 1.0 ? inputs[:yfac_laguerre] : inputs[:yfac_laguerre]/(inputs[:yscale]*0.5)
    tol = 1e-6                                       # normals closer than this are the same face

    xb = Array(xb); yb = Array(yb)
    connijk = Array(mesh.connijk); poin_in_bdy_edge = Array(mesh.poin_in_bdy_edge)
    ip2gip  = Array(mesh.ip2gip)
    edges = [iedge for iedge = 1:size(mesh.bdy_edge_type, 1) if mesh.bdy_edge_type[iedge] == "Laguerre"]
    nsemi = length(edges)
    rank  = (MPI.Initialized() && MPI.Comm_size(comm) > 1) ? MPI.Comm_rank(comm) : 0

    # Outward unit normal of every Laguerre edge, from its end nodes, pointing
    # away from the centroid of its element.
    enormal = Vector{NTuple{2,Float64}}(undef, nsemi)
    flip    = falses(nsemi)                          # reverse the edge's node order
    for (e, iedge) in enumerate(edges)
        iel = mesh.bdy_edge_in_elem[iedge]
        p1 = poin_in_bdy_edge[iedge, 1]; p2 = poin_in_bdy_edge[iedge, ngl]
        tx = xb[p2] - xb[p1]; ty = yb[p2] - yb[p1]; tl = hypot(tx, ty)
        nx, ny = ty/tl, -tx/tl
        cx = 0.0; cy = 0.0
        for j = 1:ngl, i = 1:ngl
            cx += xb[connijk[iel,i,j]]; cy += yb[connijk[iel,i,j]]
        end
        cx /= ngl^2; cy /= ngl^2
        if nx*(cx - xb[p1]) + ny*(cy - yb[p1]) > 0
            nx, ny = -nx, -ny
        end
        # ξ runs along the edge, η along n: the element is right-handed
        # (Je > 0) iff t × n > 0, otherwise its base nodes are taken in the
        # reverse order.
        flip[e] = tx*ny - ty*nx < 0
        enormal[e] = (nx, ny)
    end
    same(a, b) = hypot(a[1] - b[1], a[2] - b[2]) <= tol

    # Local columns: one per (base node, face normal). A base node on a straight
    # face has one; a corner between two Laguerre faces has two.
    lnorm = Dict{Int, Vector{NTuple{2,Float64}}}()   # base node -> normals of its columns
    for (e, iedge) in enumerate(edges), k = 1:ngl
        ip = poin_in_bdy_edge[iedge, k]
        v = get!(lnorm, ip, NTuple{2,Float64}[])
        any(o -> same(o, enormal[e]), v) || push!(v, enormal[e])
    end

    # All columns of all ranks, as (gid, nx, ny, rank), to number them and to
    # find the corners consistently on every rank.
    loc = Float64[]
    for (ip, v) in lnorm, n in v
        append!(loc, (Float64(ip2gip[ip]), n[1], n[2], Float64(rank)))
    end
    allv = _laguerre_allgather(loc, comm)
    ent  = [(Int(allv[4m-3]), allv[4m-2], allv[4m-1], Int(allv[4m])) for m = 1:length(allv)÷4]
    sort!(ent, by = t -> (t[1], atan(t[3], t[2]), t[2], t[3], t[4]))
    # Global columns, in (gid, angle of the normal) order: (gid, normal).
    # Without corners this is the order of the base gids: the ids of a
    # single face are unchanged.
    gcols   = Tuple{Int,NTuple{2,Float64}}[]
    colsof  = Dict{Int, Vector{Int}}()               # gid -> its global columns
    ownerof = Dict{Int, Int}()                       # gid -> lowest rank with a column there
    for (g, nx, ny, r) in ent
        ownerof[g] = min(get(ownerof, g, r), r)
        v = get!(colsof, g, Int[])
        any(c -> same(gcols[c][2], (nx, ny)), v) && continue
        push!(gcols, (g, (nx, ny))); push!(v, length(gcols))
    end
    gcolumn(g, n) = colsof[g][findfirst(c -> same(gcols[c][2], n), colsof[g])]
    corners = sort!([g for (g, v) in colsof if length(v) == 2])
    for (g, v) in colsof
        length(v) > 2 && error("Laguerre layer: $(length(v)) Laguerre faces meet at global node $g; at most two can.")
    end

    # A corner must be convex: each face, followed away from the corner, must
    # lie on the inner side of the other face. Otherwise the columns of the two
    # faces would cross (or run into the domain).
    concave = 0
    for (e, iedge) in enumerate(edges), (k, kopp) in ((1, ngl), (ngl, 1))
        ip = poin_in_bdy_edge[iedge, k]; g = Int(ip2gip[ip])
        length(colsof[g]) == 2 || continue
        po = poin_in_bdy_edge[iedge, kopp]
        other = gcols[first(c for c in colsof[g] if !same(gcols[c][2], enormal[e]))][2]
        if other[1]*(xb[po] - xb[ip]) + other[2]*(yb[po] - yb[ip]) > 0
            concave = 1
        end
    end
    if MPI.Initialized() && MPI.Comm_size(comm) > 1
        concave = MPI.Allreduce(concave, MPI.MAX, comm)
    end
    concave > 0 && error("Laguerre layer: two Laguerre faces meet at a concave corner; only convex corners are supported.")

    # Columns: local ids of the new nodes.
    col     = Dict{Tuple{Int,Int}, Vector{Int}}()    # (base node, global column) -> node ids, j = 1..ngr
    x_new = copy(xb[1:npoin]); y_new = copy(yb[1:npoin])
    gidof = Int[]                                    # global id of every new node
    iter  = npoin
    function newnode!(x, y, gid)
        push!(x_new, x); push!(y_new, y); push!(gidof, gid)
        iter += 1
        return iter
    end
    off(c) = Int(mesh.gnpoin) + (c - 1)*(ngr - 1)
    function column!(ip, n)
        c = gcolumn(Int(ip2gip[ip]), n)
        get!(col, (ip, c)) do
            ids = Vector{Int}(undef, ngr); ids[1] = ip
            for j = 2:ngr
                ids[j] = newnode!(xb[ip] + n[1]*fx*ξ[j], yb[ip] + n[2]*fy*ξ[j], off(c) + (j - 1))
            end
            ids
        end
    end
    connijk_lag = zeros(TInt, nsemi, ngl, ngr, 1)
    for (e, iedge) in enumerate(edges), i = 1:ngl
        ip = poin_in_bdy_edge[iedge, flip[e] ? ngl + 1 - i : i]
        # the column's normal is that of the first edge through ip (as built so far)
        n  = lnorm[ip][findfirst(o -> same(o, enormal[e]), lnorm[ip])]
        connijk_lag[e, i, :, 1] .= column!(ip, n)
    end

    # Corner elements, Laguerre in both directions: node (i, j) at
    #     x = x_c + ξ_i dA + ξ_j dB,   dA,B = (n_x fx, n_y fy) of faces A, B,
    # which fills the wedge between the two columns of the corner, whose
    # edges j = 1 and i = 1 are the columns of A and B. A and B are ordered so
    # that dA × dB > 0 (right-handed). Built on the lowest rank with a column
    # at the corner, which also builds any column it does not have.
    nglob   = Int(mesh.gnpoin) + length(gcols)*(ngr - 1)
    localof = Dict{Int,Int}(Int(ip2gip[ip]) => ip for ip in keys(lnorm))
    cconn   = Array{TInt,3}[]
    for (ic, g) in enumerate(corners)
        ownerof[g] == rank || continue
        ip = localof[g]
        a, b = colsof[g]
        nA = gcols[a][2]; nB = gcols[b][2]
        dA = (nA[1]*fx, nA[2]*fy); dB = (nB[1]*fx, nB[2]*fy)
        cr = dA[1]*dB[2] - dA[2]*dB[1]
        abs(cr) <= 1e-12*max(hypot(dA...), hypot(dB...))^2 &&
            error("Laguerre layer: the columns of the corner at global node $g are parallel; " *
                  "set both :xfac_laguerre and :yfac_laguerre to non-zero values.")
        if cr < 0
            nA, nB = nB, nA; dA, dB = dB, dA
        end
        cA = column!(ip, any(o -> same(o, nA), lnorm[ip]) ? lnorm[ip][findfirst(o -> same(o, nA), lnorm[ip])] : nA)
        cB = column!(ip, any(o -> same(o, nB), lnorm[ip]) ? lnorm[ip][findfirst(o -> same(o, nB), lnorm[ip])] : nB)
        C = zeros(TInt, 1, ngr, ngr)
        C[1, :, 1] .= cA; C[1, 1, :] .= cB
        base = nglob + (ic - 1)*(ngr - 1)^2
        for j = 2:ngr, i = 2:ngr
            C[1, i, j] = newnode!(xb[ip] + ξ[i]*dA[1] + ξ[j]*dB[1],
                                  yb[ip] + ξ[i]*dA[2] + ξ[j]*dB[2],
                                  base + (j - 2)*(ngr - 1) + (i - 1))
        end
        push!(cconn, C)
    end
    connijk_lag_corner = isempty(cconn) ? zeros(TInt, 0, ngr, ngr) : cat(cconn...; dims = 1)

    ip2gip_new = zeros(TInt, iter)
    ip2gip_new[1:npoin] .= ip2gip[1:npoin]
    ip2gip_new[npoin+1:iter] .= gidof

    return (; connijk_lag, connijk_lag_corner, x = x_new, y = y_new, ip2gip = ip2gip_new, npoin = iter,
            nelem_semi_inf = nsemi, nelem_corner = size(connijk_lag_corner, 1),
            ncol_global = length(gcols), ncorner_global = length(corners))
end

# Gather a Float64 vector from all ranks (in rank order); serial: itself.
function _laguerre_allgather(loc::Vector{Float64}, comm)
    (MPI.Initialized() && MPI.Comm_size(comm) > 1) || return loc
    counts = MPI.Allgather(Cint[length(loc)], comm)
    v = Vector{Float64}(undef, sum(counts))
    MPI.Allgatherv!(loc, MPI.VBuffer(v, counts), comm)
    return v
end

"""
    laguerre_transfer_layer_2D!(q, mesh, omesh, q_old, inputs, comm)

After an AMR step, fill the layer rows of `q` (on the new mesh `mesh`) from
the solution `q_old` on the old mesh `omesh`. The finite-element rows of `q`
must already hold the transferred solution (the base nodes, j = 1, are
finite-element nodes and are not touched).

The layer is refined only along the face: a column keeps its Laguerre nodes
in η, and the old and new layer elements differ only in ξ. Node j of a new
column at base point P is therefore interpolated, with the old element's
Lagrange basis in ξ, from node j of the old layer element whose edge contains
P (exact for the old polynomial). The old layer elements are gathered from
all ranks, since repartitioning can move a column to another rank.
Collective: call it on every rank.
"""
function laguerre_transfer_layer_2D!(q, mesh, omesh, q_old, inputs, comm)
    ngl, ngr = Int(mesh.ngl), Int(mesh.ngr)
    nf = size(q, 2)
    ξ  = Array(basis_structs_ξ_ω!(inputs[:interpolation_nodes], ngl - 1, CPU()).ξ)

    # Old layer elements, packed as [x_A, y_A, x_B, y_B, d_x, d_y, values(i, j, f)]:
    # A and B are the base nodes i = 1 and i = ngl, d the unit column
    # direction (a corner node carries the columns of two faces).
    oX = Array(omesh.coords); oc = Array(omesh.connijk_lag)
    coldir(X, base, far) = (d = (X[1,far] - X[1,base], X[2,far] - X[2,base]); d ./ hypot(d...))
    stride = 6 + ngl*ngr*nf
    loc = Float64[]
    for e = 1:Int(omesh.nelem_semi_inf)
        a = oc[e, 1, 1, 1]; b = oc[e, ngl, 1, 1]
        append!(loc, (oX[1,a], oX[2,a], oX[1,b], oX[2,b], coldir(oX, a, oc[e, 1, ngr, 1])...))
        for f = 1:nf, j = 1:ngr, i = 1:ngl
            push!(loc, q_old[oc[e, i, j, 1], f])
        end
    end
    allv = _laguerre_allgather(loc, comm)
    nold = length(allv) ÷ stride

    X = Array(mesh.coords); c = Array(mesh.connijk_lag)
    ℓ = zeros(ngl)
    for e = 1:Int(mesh.nelem_semi_inf), i = 1:ngl
        b = c[e, i, 1, 1]
        px, py = X[1,b], X[2,b]
        dx, dy = coldir(X, b, c[e, i, ngr, 1])
        # old element of the same face whose edge contains P, and P's ξ on it
        k = 0; ξp = 0.0
        for o = 1:nold
            off = (o - 1)*stride
            ax, ay, bx, by = allv[off+1], allv[off+2], allv[off+3], allv[off+4]
            hypot(allv[off+5] - dx, allv[off+6] - dy) <= 1e-6 || continue
            tx, ty = bx - ax, by - ay; L2 = tx*tx + ty*ty
            t  = ((px - ax)*tx + (py - ay)*ty)/L2
            d2 = (px - ax - t*tx)^2 + (py - ay - t*ty)^2
            if -1e-8 <= t <= 1 + 1e-8 && d2 <= 1e-12*L2
                k = o; ξp = clamp(2t - 1, -1.0, 1.0); break
            end
        end
        k == 0 && error("Laguerre AMR transfer: no old layer element contains the base node at ($px, $py)")
        for m = 1:ngl                      # Lagrange basis on the LGL nodes at ξp
            ℓ[m] = prod((ξp - ξ[n])/(ξ[m] - ξ[n]) for n = 1:ngl if n != m)
        end
        off = (k - 1)*stride + 6
        for j = 2:ngr
            ip = c[e, i, j, 1]
            for f = 1:nf
                s = 0.0
                for m = 1:ngl
                    s += ℓ[m]*allv[off + ((f - 1)*ngr + (j - 1))*ngl + m]
                end
                q[ip, f] = s
            end
        end
    end

    # Corner elements do not change with AMR (they depend only on the corner
    # node and the face normals): copy every node but the corner itself from
    # the old corner element at the same place, packed as
    # [x_c, y_c, dA_x, dA_y, dB_x, dB_y, values(i, j, f)].
    if mesh.nsd == 2
        ocn = Array(omesh.connijk_lag_corner)
        cstride = 6 + ngr*ngr*nf
        loc = Float64[]
        for e = 1:Int(omesh.nelem_corner)
            o = ocn[e,1,1]; a = ocn[e,ngr,1]; b = ocn[e,1,ngr]
            append!(loc, (oX[1,o], oX[2,o], oX[1,a] - oX[1,o], oX[2,a] - oX[2,o], oX[1,b] - oX[1,o], oX[2,b] - oX[2,o]))
            for f = 1:nf, j = 1:ngr, i = 1:ngr
                push!(loc, q_old[ocn[e,i,j], f])
            end
        end
        callv = _laguerre_allgather(loc, comm)
        cn = Array(mesh.connijk_lag_corner)
        for e = 1:Int(mesh.nelem_corner)
            o = cn[e,1,1]; a = cn[e,ngr,1]; b = cn[e,1,ngr]
            dA = (X[1,a] - X[1,o], X[2,a] - X[2,o]); dB = (X[1,b] - X[1,o], X[2,b] - X[2,o])
            tol2 = 1e-12*max(sum(abs2, dA), sum(abs2, dB))
            k = 0; swap = false
            for m = 1:length(callv)÷cstride
                off = (m - 1)*cstride
                (callv[off+1] - X[1,o])^2 + (callv[off+2] - X[2,o])^2 <= tol2 || continue
                oA = (callv[off+3], callv[off+4]); oB = (callv[off+5], callv[off+6])
                if sum(abs2, oA .- dA) <= tol2 && sum(abs2, oB .- dB) <= tol2
                    k = m; break
                elseif sum(abs2, oA .- dB) <= tol2 && sum(abs2, oB .- dA) <= tol2
                    k = m; swap = true; break
                end
            end
            k == 0 && error("Laguerre AMR transfer: no old corner element at ($(X[1,o]), $(X[2,o]))")
            off = (k - 1)*cstride + 6
            for f = 1:nf, j = 1:ngr, i = 1:ngr
                (i == 1 && j == 1) && continue
                io, jo = swap ? (j, i) : (i, j)
                q[cn[e,i,j], f] = callv[off + ((f - 1)*ngr + (jo - 1))*ngr + io]
            end
        end
    end
    return q
end

"""
    build_metric_terms_corner!(metrics, mesh, inputs)

Metric terms of the 2D Laguerre corner elements (laguerre_layer.jl): their
nodes are x = x_c + ξ dA + η dB, an affine map, so the metrics are constant
over each element and taken from its edge nodes:
dx/dξ = (x(ngr,1) - x(1,1))/ξ_ngr, dx/dη = (x(1,ngr) - x(1,1))/ξ_ngr.
`metrics` from allocate_metrics_laguerre(SD, nelem_corner, 0, ngr-1, ngr-1, ...).
"""
function build_metric_terms_corner!(metrics, mesh, inputs)
    T  = eltype(metrics.Je)
    ngr = Int(mesh.ngr)
    ξl = T(basis_structs_ξ_ω!(LGR(), ngr - 1, inputs[:laguerre_beta], CPU()).ξ[end])
    X = mesh.coords; C = mesh.connijk_lag_corner
    for e = 1:Int(mesh.nelem_corner)
        c = C[e, 1, 1]; a = C[e, ngr, 1]; b = C[e, 1, ngr]
        dxdξ = (X[1,a] - X[1,c])/ξl; dydξ = (X[2,a] - X[2,c])/ξl
        dxdη = (X[1,b] - X[1,c])/ξl; dydη = (X[2,b] - X[2,c])/ξl
        Je = dxdξ*dydη - dydξ*dxdη
        for j = 1:ngr, i = 1:ngr
            metrics.dxdξ[e,i,j] = dxdξ; metrics.dydξ[e,i,j] = dydξ
            metrics.dxdη[e,i,j] = dxdη; metrics.dydη[e,i,j] = dydη
            metrics.Je[e,i,j]   = Je
            metrics.dξdx[e,i,j] =  dydη/Je; metrics.dξdy[e,i,j] = -dxdη/Je
            metrics.dηdx[e,i,j] = -dydξ/Je; metrics.dηdy[e,i,j] =  dxdξ/Je
        end
    end
    return metrics
end

"""
    DSS_mass_corner!(M, mesh, ω_lag, Je)

Add the (diagonal, inexact) mass of the 2D Laguerre corner elements,
ω_i ω_j Je, to the lumped mass vector `M` (local assembly).
"""
function DSS_mass_corner!(M, mesh, ω_lag, Je)
    C = mesh.connijk_lag_corner; ngr = Int(mesh.ngr)
    for e = 1:Int(mesh.nelem_corner), j = 1:ngr, i = 1:ngr
        M[C[e,i,j]] += ω_lag[i]*ω_lag[j]*Je[e,i,j]
    end
    return M
end

"""
    laguerre_corner_far_nodes(connijk_lag_corner, coords, nelem_corner, ngr)

Far nodes (i = ngr or j = ngr) of the 2D Laguerre corner elements, as
(node, nx, ny) with n the unit vector from the corner node: the direction of
the face column for the two nodes the corner shares with the face layers.
"""
function laguerre_corner_far_nodes(connijk_lag_corner, coords, nelem_corner, ngr)
    out = Tuple{Int,Float64,Float64}[]
    for e = 1:Int(nelem_corner), j = 1:ngr, i = 1:ngr
        (i == ngr || j == ngr) || continue
        c = connijk_lag_corner[e,1,1]; ip = connijk_lag_corner[e,i,j]
        dx = coords[1,ip] - coords[1,c]; dy = coords[2,ip] - coords[2,c]; d = hypot(dx, dy)
        push!(out, (Int(ip), dx/d, dy/d))
    end
    return out
end

"""
    laguerre_corner_subcells(mesh)

The (ngr-1)^2 linear sub-cells of every 2D Laguerre corner element, as node
4-tuples in the order the output writers use for the other elements.
"""
function laguerre_corner_subcells(mesh)
    out = NTuple{4,Int}[]
    mesh.nsd == 2 || return out
    C = mesh.connijk_lag_corner; ngr = Int(mesh.ngr)
    for e = 1:Int(mesh.nelem_corner), i = 1:ngr-1, j = 1:ngr-1
        push!(out, (C[e,i,j], C[e,i+1,j], C[e,i+1,j+1], C[e,i,j+1]))
    end
    return out
end
