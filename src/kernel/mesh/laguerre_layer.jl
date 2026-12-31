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
