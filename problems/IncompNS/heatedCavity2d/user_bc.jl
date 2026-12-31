# No slip everywhere. T is given on the side walls; the other two are insulated.
function user_bc_dirichlet!(q, coords, t::AbstractFloat, tag::String, qbdy::AbstractArray, nx, ny, qe, ::TOTAL)
    qbdy[2] = 0.0
    qbdy[3] = 0.0
    abs(coords[1]) < 1e-8     && (qbdy[4] = q[1])
    abs(coords[1] - 1) < 1e-8 && (qbdy[4] = 0.0)
end
