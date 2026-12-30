function user_bc_dirichlet!(q, coords, t::AbstractFloat, tag::String, qbdy::AbstractArray, qe, ::TOTAL)
    if tag == "left"
        qbdy[2] = q[1]*ch1_U(t)
    end
    # right: nothing prescribed = outlet, p = 0
end
