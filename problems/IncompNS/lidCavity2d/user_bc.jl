# The two upper corners lie on the lid and on a side wall: u = 1/2 there, from both sides. On
# this singular problem it is much closer to the reference than u = 0 or u = 1.
function user_bc_dirichlet!(q, coords, t::AbstractFloat, tag::String, qbdy::AbstractArray, nx, ny, qe, ::TOTAL)
    x, y  = coords[1], coords[2]
    atlid = abs(y - 1) < 1e-8
    edge  = abs(x) < 1e-8 || abs(x - 1) < 1e-8
    qbdy[2] = atlid ? (edge ? 0.5 : 1.0)*q[1] : 0.0
    qbdy[3] = 0.0
end
