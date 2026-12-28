# Exact solution on the finite boundaries (and on the inherited layer sides).
function user_bc_dirichlet!(q, coords, t::AbstractFloat, tag::String, qbdy::AbstractArray, nx, ny, qe, ::TOTAL)
    qbdy[1] = oblique_exact(coords[1], coords[2])
end
