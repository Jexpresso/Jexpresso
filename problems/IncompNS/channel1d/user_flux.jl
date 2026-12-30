# Fluxes without the pressure: rhs! adds its gradient after the pressure solve.
function user_flux!(F, G, SD::NSD_1D, q, qe, mesh::St_mesh, ::CL, ::TOTAL; neqs=2, ip=1)
    F[1] = 0.0                                   # constant density
    F[2] = q[2]*q[2]/q[1]
end
