# Laguerre layer transfer after AMR (laguerre_transfer_layer_2D!): exactness.
#
# The layer is refined along the face only, so a new column's values are the
# old layer element's polynomial in ξ, evaluated at the new base point. With a
# field that is one polynomial of degree nop along the face, refining some
# edges (split in two) and coarsening them back must reproduce it to round-off,
# for any face orientation.
using Jexpresso, MPI, Test
const J = Jexpresso
MPI.Initialized() || MPI.Init()

const nop = 4
const ngl = nop + 1
const ngr = 9
const nf  = 3
const ξ   = Array(J.basis_structs_ξ_ω!(J.LGL(), nop, J.CPU()).ξ)

# Layer on edges (s0, s1) of a straight face through A with direction θ; node
# (i, j) at arclength s along the face and height (j-1)*0.7 along the normal.
function layer(edges; A = (0.3, 10.0), θ = 0.0)
    t = (cos(θ), sin(θ)); n = (-sin(θ), cos(θ))
    X = zeros(3, 0); conn = zeros(Int, length(edges), ngl, ngr, 1); s_of = Float64[]
    for (e, (s0, s1)) in enumerate(edges), i = 1:ngl, j = 1:ngr
        s = s0 + (ξ[i] + 1)/2*(s1 - s0); h = (j - 1)*0.7
        X = hcat(X, [A[1] + s*t[1] + h*n[1], A[2] + s*t[2] + h*n[2], 0.0])
        push!(s_of, s); conn[e, i, j, 1] = size(X, 2)
    end
    (; ngl, ngr, nsd = 2, coords = X, connijk_lag = conn, nelem_semi_inf = length(edges), s_of,
     connijk_lag_corner = zeros(Int, 0, ngr, ngr), nelem_corner = 0)
end

f(s, j, k) = (1 + 0.3k)*s^nop - 2s^3 + 0.5j*s + j^2 + k

function maxerr(q, lay, ref)
    err = 0.0
    for e = 1:lay.nelem_semi_inf, i = 1:ngl, j = 2:ngr
        ip = lay.connijk_lag[e, i, j, 1]
        for k = 1:nf
            err = max(err, abs(q[ip, k] - ref(ip, j, k)))
        end
    end
    err
end

@testset "Laguerre layer transfer after AMR" begin
    inputs = Dict{Symbol,Any}(:interpolation_nodes => J.LGL())
    comm = MPI.COMM_WORLD
    for θ in (0.0, deg2rad(30.0), deg2rad(90.0), deg2rad(200.0))
        old = layer([(0.0, 1.0), (1.0, 2.0), (2.0, 4.0), (4.0, 6.0)]; θ)
        new = layer([(0.0, 0.5), (0.5, 1.0), (1.0, 1.5), (1.5, 2.0), (2.0, 4.0), (4.0, 6.0)]; θ)
        qo = zeros(size(old.coords, 2), nf)
        for ip in axes(qo, 1), k = 1:nf
            j = findfirst(c -> c == ip, old.connijk_lag)[3]
            qo[ip, k] = f(old.s_of[ip], j, k)
        end
        scale = maximum(abs, qo)
        # refine
        q = fill(NaN, size(new.coords, 2), nf)
        J.laguerre_transfer_layer_2D!(q, new, old, qo, inputs, comm)
        @test maxerr(q, new, (ip, j, k) -> f(new.s_of[ip], j, k)) <= 1e-13*scale
        # coarsen back
        q2 = fill(NaN, size(old.coords, 2), nf)
        J.laguerre_transfer_layer_2D!(q2, old, new, q, inputs, comm)
        @test maxerr(q2, old, (ip, j, k) -> qo[ip, k]) <= 1e-13*scale
    end
end
