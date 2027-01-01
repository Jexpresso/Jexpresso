function user_bc_dirichlet!(q, coords, t::AbstractFloat, tag::String, qbdy::AbstractArray, nx, ny, qe, ::TOTAL)
    if tag == "inflow"
        y = coords[2]
        qbdy[2] = q[1]*4*1.5*y*(0.41 - y)/0.41^2       # maximum 1.5, mean 1
        qbdy[3] = 0.0
    elseif tag == "wall" || tag == "cylinder"
        qbdy[2] = 0.0
        qbdy[3] = 0.0
    end
    # outlet: nothing prescribed, p = 0
end
