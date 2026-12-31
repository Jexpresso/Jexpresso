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
 * Columns are keyed by their base node: two edges sharing a base node share
   its column. The face must be straight there (both edges with the same
   normal); a corner between two Laguerre faces is not supported yet.
 * Global ids: the column of base node b gets
     gid = gnpoin + (rank of gid(b) among all column bases - 1)*(ngr-1) + (j-1),

 the ranks being taken over the bases of all MPI ranks. This depends on
 nothing but the base node's own global id, so it holds for any orientation,
 edge length and position of the face (also after AMR, where the edges of the
 face have different lengths), and a column shared by two ranks gets the same
 ids on both.

 Used by the mesh builder (mesh.jl), which also rebuilds the mesh after AMR.
==============================================================================#

"""
    laguerre_base_gids(ip2gip, bases, comm)

Sorted global ids of the base nodes of all Laguerre columns, over all MPI
ranks. `bases` are the local ids of this rank's base nodes (may be empty).
Collective: call it on every rank of `comm`.
"""
function laguerre_base_gids(ip2gip, bases, comm)
    loc = sort!(unique(Int[Int(ip2gip[ip]) for ip in bases]))   # typed: may be empty on a rank
    allb = if MPI.Initialized() && MPI.Comm_size(comm) > 1
        counts = MPI.Allgather(Cint[length(loc)], comm)
        allv = Vector{Int}(undef, sum(counts))
        MPI.Allgatherv!(loc, MPI.VBuffer(allv, counts), comm)
        allv
    else
        loc
    end
    return sort!(unique(allb))
end

"""
    laguerre_layer_gid(gnpoin, allb, gbase, j, ngr)

Global id of node `j` (2..ngr) of the column whose base node has global id
`gbase`; `allb` from `laguerre_base_gids`, `gnpoin` the number of
finite-element global nodes.
"""
laguerre_layer_gid(gnpoin, allb, gbase, j, ngr) =
    Int(gnpoin) + (searchsortedfirst(allb, Int(gbase)) - 1)*(Int(ngr) - 1) + (j - 1)

"""
    build_laguerre_layer_2D(xb, yb, mesh, inputs, comm)

Layer nodes on the "Laguerre" boundary edges of a 2D mesh whose finite-element
nodes have coordinates `xb`, `yb` (length >= mesh.npoin). Returns a NamedTuple:
`connijk_lag` (nelem_semi_inf, ngl, ngr, 1), `x`, `y` and `ip2gip` extended to
the new nodes, `npoin` (finite + layer), `nelem_semi_inf`, and `ncol_global`
(number of columns over all ranks).
"""
function build_laguerre_layer_2D(xb, yb, mesh, inputs, comm)
    ngl, ngr, npoin = Int(mesh.ngl), Int(mesh.ngr), Int(mesh.npoin)
    gr = basis_structs_ξ_ω!(LGR(), ngr - 1, inputs[:laguerre_beta], CPU())
    ξ  = Array(gr.ξ)
    fx = inputs[:xscale] == 1.0 ? inputs[:xfac_laguerre] : inputs[:xfac_laguerre]/(inputs[:xscale]*0.5)
    fy = inputs[:yscale] == 1.0 ? inputs[:yfac_laguerre] : inputs[:yfac_laguerre]/(inputs[:yscale]*0.5)

    xb = Array(xb); yb = Array(yb)
    connijk = Array(mesh.connijk); poin_in_bdy_edge = Array(mesh.poin_in_bdy_edge)
    edges = [iedge for iedge = 1:size(mesh.bdy_edge_type, 1) if mesh.bdy_edge_type[iedge] == "Laguerre"]
    nsemi = length(edges)

    # Outward unit normal of every Laguerre edge, from its end nodes, pointing
    # away from the centroid of its element.
    normal = Dict{Int, NTuple{2,Float64}}()          # base node -> normal
    flip   = falses(length(edges))                   # reverse the edge's node order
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
        for k = 1:ngl
            ip = poin_in_bdy_edge[iedge, k]
            if haskey(normal, ip)
                o = normal[ip]
                hypot(o[1] - nx, o[2] - ny) > 1e-6 &&
                    error("Laguerre layer: the faces meeting at node $ip (x = $(xb[ip]), y = $(yb[ip])) have different normals " *
                          "($o vs ($nx, $ny)). Layers on several faces, with corner elements, are not supported yet.")
            else
                normal[ip] = (nx, ny)
            end
        end
    end

    # Columns: local ids of the new nodes, in edge order.
    col     = Dict{Int, Int}()                      # base node -> column index
    bases   = Int[]
    colnode = Vector{Vector{Int}}()                 # column -> node ids, j = 1..ngr
    x_new = copy(xb[1:npoin]); y_new = copy(yb[1:npoin])
    connijk_lag = zeros(TInt, nsemi, ngl, ngr, 1)
    iter = npoin
    for (e, iedge) in enumerate(edges), i = 1:ngl
        ip = poin_in_bdy_edge[iedge, flip[e] ? ngl + 1 - i : i]
        if !haskey(col, ip)
            nx, ny = normal[ip]
            ids = Vector{Int}(undef, ngr); ids[1] = ip
            for j = 2:ngr
                iter += 1
                push!(x_new, xb[ip] + nx*fx*ξ[j])
                push!(y_new, yb[ip] + ny*fy*ξ[j])
                ids[j] = iter
            end
            push!(colnode, ids); push!(bases, ip); col[ip] = length(colnode)
        end
        connijk_lag[e, i, :, 1] .= colnode[col[ip]]
    end

    # Global ids from the base nodes' global ids, consistent across ranks.
    allb = laguerre_base_gids(mesh.ip2gip, bases, comm)
    ip2gip_new = zeros(TInt, iter)
    ip2gip_new[1:npoin] .= Array(mesh.ip2gip)[1:npoin]
    for (c, ip) in enumerate(bases), j = 2:ngr
        ip2gip_new[colnode[c][j]] = laguerre_layer_gid(mesh.gnpoin, allb, mesh.ip2gip[ip], j, ngr)
    end

    return (; connijk_lag, x = x_new, y = y_new, ip2gip = ip2gip_new, npoin = iter,
            nelem_semi_inf = nsemi, ncol_global = length(allb))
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

    # Old layer elements, packed as [x_A, y_A, x_B, y_B, values(i, j, f)]:
    # A and B are the base nodes i = 1 and i = ngl.
    oX = Array(omesh.coords); oc = Array(omesh.connijk_lag)
    stride = 4 + ngl*ngr*nf
    loc = Float64[]
    for e = 1:Int(omesh.nelem_semi_inf)
        a = oc[e, 1, 1, 1]; b = oc[e, ngl, 1, 1]
        append!(loc, (oX[1,a], oX[2,a], oX[1,b], oX[2,b]))
        for f = 1:nf, j = 1:ngr, i = 1:ngl
            push!(loc, q_old[oc[e, i, j, 1], f])
        end
    end
    allv = if MPI.Initialized() && MPI.Comm_size(comm) > 1
        counts = MPI.Allgather(Cint[length(loc)], comm)
        v = Vector{Float64}(undef, sum(counts))
        MPI.Allgatherv!(loc, MPI.VBuffer(v, counts), comm)
        v
    else
        loc
    end
    nold = length(allv) ÷ stride

    X = Array(mesh.coords); c = Array(mesh.connijk_lag)
    ℓ = zeros(ngl)
    for e = 1:Int(mesh.nelem_semi_inf), i = 1:ngl
        b = c[e, i, 1, 1]
        px, py = X[1,b], X[2,b]
        # old element whose edge contains P, and P's ξ on it
        k = 0; ξp = 0.0
        for o = 1:nold
            off = (o - 1)*stride
            ax, ay, bx, by = allv[off+1], allv[off+2], allv[off+3], allv[off+4]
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
        off = (k - 1)*stride + 4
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
    return q
end
