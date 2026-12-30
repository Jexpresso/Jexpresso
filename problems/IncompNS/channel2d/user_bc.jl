function user_bc_dirichlet!(q, coords, t::AbstractFloat, tag::String, qbdy::AbstractArray, nx, ny, qe, ::TOTAL)
    if tag == "inflow"
        qbdy[2] = q[1]*ch2_u(coords[2])
        qbdy[3] = 0.0
    elseif tag == "no_slip"
        qbdy[2] = 0.0
        qbdy[3] = 0.0
    elseif tag == "free_slip"
        un = q[2]*nx + q[3]*ny
        qbdy[2] = q[2] - un*nx
        qbdy[3] = q[3] - un*ny
    end
    # outflow: nothing prescribed = outlet, p = 0
end
