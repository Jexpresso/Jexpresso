# 2D Laguerre layer with corners (build_laguerre_layer_2D, laguerre_layer.jl).
#
# The builder is called on small mock meshes (only the fields it reads):
#  * serial: a 2x2 box with Laguerre faces on the right and top. Node and
#    column counts, contiguous global ids, the corner element's nodes
#    x_c + ξ_i dA + ξ_j dB, shared edges with the face columns, and the AMR
#    transfer of the layer and corner from the 2x2 box to a 4x4 box (exact
#    for a polynomial field). Errors on a concave corner and on parallel
#    columns.
#  * 2 ranks: the two faces of a corner on different ranks, so the corner's
#    owner (rank 0) has a column of one face only and must build the other.
#    The global ids and coordinates of all layer and corner nodes must agree
#    between the ranks and with a one-rank build of the same mesh.
using Jexpresso, MPI, Test
const J = Jexpresso
MPI.Initialized() || MPI.Init()

const nop = 4
const ngl = nop + 1
const ngr = 7
const ξl  = Array(J.basis_structs_ξ_ω!(J.LGL(), nop, J.CPU()).ξ)

inputs_for(; fx = 0.3, fy = 0.4) = Dict{Symbol,Any}(:laguerre_beta => 1.0, :xscale => 1.0, :yscale => 1.0,
                                                    :xfac_laguerre => fx, :yfac_laguerre => fy,
                                                    :interpolation_nodes => J.LGL())

# Mock mesh. `quads` are (v1, v2, v3, v4) counter-clockwise, mapped bilinearly;
# `mine` the indices of the local ones. Global ids come from all quads (nodes at
# the same place share an id), so they agree between ranks. An edge is tagged
# "Laguerre" when lag(element index, edge index) is true; edges 1..4 are
# bottom (j = 1), right (i = ngl), top (j = ngl), left (i = 1).
function mock_mesh(quads, mine, lag)
    key(x, y) = (round(x; digits = 9), round(y; digits = 9))
    pos(q, i, j) = let (a, b, c, d) = q, s = (ξl[i] + 1)/2, t = (ξl[j] + 1)/2
        ((1-s)*(1-t)*a[1] + s*(1-t)*b[1] + s*t*c[1] + (1-s)*t*d[1],
         (1-s)*(1-t)*a[2] + s*(1-t)*b[2] + s*t*c[2] + (1-s)*t*d[2])
    end
    gid = Dict{NTuple{2,Float64},Int}()
    for q in quads, j = 1:ngl, i = 1:ngl
        get!(gid, key(pos(q, i, j)...), length(gid) + 1)
    end
    lid = Dict{Int,Int}(); x = Float64[]; y = Float64[]; ip2gip = Int[]
    connijk = zeros(Int, length(mine), ngl, ngl)
    for (e, m) in enumerate(mine), j = 1:ngl, i = 1:ngl
        p = pos(quads[m], i, j); g = gid[key(p...)]
        connijk[e, i, j] = get!(lid, g) do
            push!(x, p[1]); push!(y, p[2]); push!(ip2gip, g); length(x)
        end
    end
    edge(e, s, k) = s == 1 ? connijk[e, k, 1] : s == 2 ? connijk[e, ngl, k] :
                    s == 3 ? connijk[e, k, ngl] : connijk[e, 1, k]
    pbe = Vector{Vector{Int}}(); inel = Int[]; types = String[]
    for (e, m) in enumerate(mine), s = 1:4
        push!(pbe, [edge(e, s, k) for k = 1:ngl]); push!(inel, e)
        push!(types, lag(m, s) ? "Laguerre" : "wall")
    end
    mesh = (; ngl, ngr, npoin = length(x), connijk, ip2gip, gnpoin = length(gid),
            poin_in_bdy_edge = permutedims(reduce(hcat, pbe)), bdy_edge_in_elem = inel,
            bdy_edge_type = types)
    return mesh, x, y
end

box(n, L = 2.0) =
    [(((i-1)*L/n, (j-1)*L/n), (i*L/n, (j-1)*L/n), (i*L/n, j*L/n), ((i-1)*L/n, j*L/n)) for j = 1:n for i = 1:n]
# right (x = L) and top (y = L) faces
box_lag(quads, L = 2.0) = (m, s) -> (s == 2 && quads[m][2][1] == L) || (s == 3 && quads[m][3][2] == L)

# mesh-like NamedTuple of a built layer (what the transfer reads)
layer_mesh(lay) = (; ngl, ngr, nsd = 2, coords = permutedims(hcat(lay.x, lay.y)),
                   connijk_lag = lay.connijk_lag, nelem_semi_inf = lay.nelem_semi_inf,
                   connijk_lag_corner = lay.connijk_lag_corner, nelem_corner = lay.nelem_corner)

const comm = MPI.COMM_WORLD
const nr   = MPI.Comm_size(comm)

if nr == 1
@testset "Laguerre corner layer (serial)" begin
    inputs = inputs_for()
    fx, fy = inputs[:xfac_laguerre], inputs[:yfac_laguerre]
    ξ = Array(J.basis_structs_ξ_ω!(J.LGR(), ngr - 1, 1.0, J.CPU()).ξ)

    for n in (2, 3)
        q = box(n); mesh, x, y = mock_mesh(q, 1:length(q), box_lag(q))
        lay = J.build_laguerre_layer_2D(x, y, mesh, inputs, MPI.COMM_SELF)
        ncol = 2*(n*nop + 1)                         # the corner node has two columns
        @test lay.nelem_semi_inf == 2n
        @test lay.nelem_corner == 1 == lay.ncorner_global
        @test lay.ncol_global == ncol
        @test lay.npoin == mesh.npoin + ncol*(ngr - 1) + (ngr - 1)^2
        # global ids: finite ones unchanged, new ones contiguous after gnpoin
        @test lay.ip2gip[1:mesh.npoin] == mesh.ip2gip
        @test sort(lay.ip2gip[mesh.npoin+1:end]) == collect(mesh.gnpoin+1:mesh.gnpoin+ncol*(ngr-1)+(ngr-1)^2)
        # corner nodes; A = right face (dA = (fx, 0)), B = top (dB = (0, fy))
        C = lay.connijk_lag_corner
        @test (lay.x[C[1,1,1]], lay.y[C[1,1,1]]) == (2.0, 2.0)
        @test maximum(abs(lay.x[C[1,i,j]] - (2 + ξ[i]*fx)) + abs(lay.y[C[1,i,j]] - (2 + ξ[j]*fy))
                      for i = 1:ngr, j = 1:ngr) <= 1e-13
        # its edges are the face columns at the corner, which are in the face layers
        lagnodes = Set(vec(lay.connijk_lag))
        @test all(C[1,i,1] in lagnodes for i = 1:ngr) && all(C[1,1,j] in lagnodes for j = 1:ngr)
        # no two nodes at the same place
        @test length(unique(zip(lay.x, lay.y))) == lay.npoin
    end

    # AMR transfer: 2x2 -> 4x4 -> 2x2, polynomial field of degree <= nop along
    # each face, any profile along the columns.
    qo = box(2); mo, xo, yo = mock_mesh(qo, 1:4, box_lag(qo))
    qn = box(4); mn, xn, yn = mock_mesh(qn, 1:16, box_lag(qn))
    lo = J.build_laguerre_layer_2D(xo, yo, mo, inputs, MPI.COMM_SELF)
    ln = J.build_laguerre_layer_2D(xn, yn, mn, inputs, MPI.COMM_SELF)
    f(x, y, k) = k*x^2*(y - 2)^2 + (x - 2)*y^3 - 0.7k*x*y + (x > 2 && y > 2 ? (x - 2)*(y - 2)^2 : 0.0)
    for (lsrc, ldst) in ((lo, ln), (ln, lo))
        src = layer_mesh(lsrc); dst = layer_mesh(ldst)
        q_old = [f(lsrc.x[ip], lsrc.y[ip], k) for ip = 1:lsrc.npoin, k = 1:3]
        q = fill(NaN, ldst.npoin, 3)
        nfe = ldst.npoin - (ldst.ncol_global*(ngr - 1) + (ngr - 1)^2)
        for ip = 1:nfe                      # finite rows: already transferred
            q[ip, :] .= [f(ldst.x[ip], ldst.y[ip], k) for k = 1:3]
        end
        J.laguerre_transfer_layer_2D!(q, dst, src, q_old, inputs, MPI.COMM_SELF)
        ref = [f(ldst.x[ip], ldst.y[ip], k) for ip = 1:ldst.npoin, k = 1:3]
        @test !any(isnan, q)
        @test maximum(abs, q .- ref) <= 1e-11*maximum(abs, ref)
    end

    # concave corner (L-shaped domain, faces meeting at the re-entrant corner)
    L = [((0.,0.),(1.,0.),(1.,1.),(0.,1.)), ((1.,0.),(2.,0.),(2.,1.),(1.,1.)), ((0.,1.),(1.,1.),(1.,2.),(0.,2.))]
    mesh, x, y = mock_mesh(L, 1:3, (m, s) -> (m == 2 && s == 3) || (m == 3 && s == 2))
    @test_throws ErrorException J.build_laguerre_layer_2D(x, y, mesh, inputs, MPI.COMM_SELF)
    # parallel corner columns (yfac = 0)
    q = box(2); mesh, x, y = mock_mesh(q, 1:4, box_lag(q))
    @test_throws ErrorException J.build_laguerre_layer_2D(x, y, mesh, inputs_for(fy = 0.0), MPI.COMM_SELF)
end
end

if nr == 2
@testset "Laguerre corner layer (2 ranks, owner without a face column)" begin
    inputs = inputs_for()
    r = MPI.Comm_rank(comm)
    # One element of [1,2]^2 per rank (the same square): rank 0 has its top
    # edge as a Laguerre face, rank 1 its right edge. The corner (2, 2) gets
    # columns from both ranks; its owner, rank 0, has only the top one.
    sq = ((1.,1.), (2.,1.), (2.,2.), (1.,2.))
    quads = [sq, sq]
    lag(m, s) = (m == 1 && s == 3) || (m == 2 && s == 2)
    mesh, x, y = mock_mesh(quads, [r + 1], lag)
    lay = J.build_laguerre_layer_2D(x, y, mesh, inputs, comm)
    @test lay.ncorner_global == 1
    @test lay.nelem_corner == (r == 0 ? 1 : 0)
    @test lay.ncol_global == 2ngl

    # (gid, x, y) of every new node on this rank, gathered on all ranks
    loc = Float64[]
    for ip = mesh.npoin+1:lay.npoin
        append!(loc, (lay.ip2gip[ip], lay.x[ip], lay.y[ip]))
    end
    allv = J._laguerre_allgather(loc, comm)
    seen = Dict{Int,NTuple{2,Float64}}(); consistent = true
    for m = 1:length(allv)÷3
        gq = Int(allv[3m-2]); p = (allv[3m-1], allv[3m])
        consistent &= maximum(abs.(get!(seen, gq, p) .- p)) <= 1e-13
    end
    @test consistent

    # one-rank build of both elements: the same ids at the same places
    ms, xs, ys = mock_mesh(quads, [1, 2], lag)
    ls = J.build_laguerre_layer_2D(xs, ys, ms, inputs, MPI.COMM_SELF)
    ref = Dict(Int(ls.ip2gip[ip]) => (ls.x[ip], ls.y[ip]) for ip = ms.npoin+1:ls.npoin)
    @test Set(keys(seen)) == Set(keys(ref))
    @test all(maximum(abs.(seen[k] .- ref[k])) <= 1e-13 for k in keys(ref))
end
end
