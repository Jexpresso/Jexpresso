#==============================================================================
 Laguerre semi-infinite layer, 2D: global ids of the layer nodes.

 Every node of a "Laguerre" boundary edge (the base node) carries a column of
 ngr-1 layer nodes, j = 2..ngr. The column of base node b gets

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

"Local ids of the base nodes (nodes of the \"Laguerre\" boundary edges) of a 2D mesh."
laguerre_bases_2D(mesh) = unique(Int[mesh.poin_in_bdy_edge[iedge, k]
                                     for iedge = 1:size(mesh.bdy_edge_type, 1)
                                     if mesh.bdy_edge_type[iedge] == "Laguerre"
                                     for k = 1:mesh.ngl])
