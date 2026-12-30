# Fluxes without the pressure: rhs! adds its gradient after the pressure solve.
function user_flux!(F, G, H, q, qe, mesh::St_mesh, ::CL, ::TOTAL; neqs=4, ip=1, kwargs...)
    ρ, ρu, ρv, ρw = q[1], q[2], q[3], q[4]
    u = ρu/ρ; v = ρv/ρ; w = ρw/ρ
    F[1] = 0.0;    G[1] = 0.0;    H[1] = 0.0     # constant density
    F[2] = ρu*u;   G[2] = ρu*v;   H[2] = ρu*w
    F[3] = ρv*u;   G[3] = ρv*v;   H[3] = ρv*w
    F[4] = ρw*u;   G[4] = ρw*v;   H[4] = ρw*w
end
