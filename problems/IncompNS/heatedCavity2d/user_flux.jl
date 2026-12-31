# Fluxes without the pressure: rhs! adds its gradient after the pressure solve.
function user_flux!(F, G, SD::NSD_2D, q, qe, mesh::St_mesh, ::CL, ::TOTAL; neqs=4, ip=1)
    ρ, ρu, ρv, ρT = q[1], q[2], q[3], q[4]
    u = ρu/ρ; v = ρv/ρ
    F[1] = 0.0;    G[1] = 0.0  # constant density
    F[2] = ρu*u;   G[2] = ρu*v
    F[3] = ρv*u;   G[3] = ρv*v
    F[4] = ρT*u;   G[4] = ρT*v
end
