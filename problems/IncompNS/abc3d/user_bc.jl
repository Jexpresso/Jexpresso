function user_bc_dirichlet!(q, coords, t::AbstractFloat, tag, qbdy::AbstractArray, nx, ny, nz,
                            xmin, xmax, ymin, ymax, zmin, zmax, qe, ::TOTAL)
    _, u, v, w = ins_exact(coords[1], coords[2], coords[3], t, 1.0, ABC_NU[])
    qbdy[2] = q[1]*u
    qbdy[3] = q[1]*v
    qbdy[4] = q[1]*w
end
