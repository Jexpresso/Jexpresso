#
# The shell shallow-water flux of SWsphere/user_flux.jl, q = [φ, φu, φv, φw],
# with the advecting velocity desingularized below a wet threshold (Kurganov &
# Petrova 2007, the _swe_uvel of the planar ReducedGravity cases):
#
#   u = √2 φ (φu) / √(φ⁴ + max(φ, φ_wet)⁴) ,   φ_wet = g' h_wet .
#
# It is φu/φ from h_wet up and goes to zero with φ below it. Where the layer
# outcrops, a film node holds almost no momentum, but φu/φ over a 1 mm film
# reaches 100 m/s there and that velocity advects the momentum of its
# neighbours. The mass flux φu and the pressure φ²/2 are unchanged, so mass is
# conserved as before. The same velocity is the one written to the output
# files (user_primitives.jl) and reported by the diagnostics
# (:swe_velocity_wet_depth in user_inputs.jl, which must hold the same h_wet).
#
const ATLANTIC_HWET   = 0.1                    # m
const ATLANTIC_PHIWET = 0.015*ATLANTIC_HWET    # g' h_wet, g' = ATLANTIC_GPRIME

@inline function _atlantic_uvel(φ, φu)
    φ4 = max(φ, ATLANTIC_PHIWET)
    return sqrt(2.0)*φ*φu/sqrt(φ^4 + φ4^4)
end

function user_flux!(F, G, H, SD::NSD_2D, q, qe,
                    mesh::St_mesh, ::CL, ::TOTAL; neqs=4, ip=1)

    flux = _atlantic_flux(q)
    @inbounds for eq in 1:4
        F[eq], G[eq], H[eq] = flux[3eq-2], flux[3eq-1], flux[3eq]
    end
    return nothing
end

function user_flux!(F, G, H, SD::NSD_2D, q, qe,
                    mesh::St_mesh, ::CL, ::PERT; neqs=4, ip=1)
    user_flux!(F, G, H, SD, q, qe, mesh, CL(), TOTAL(); neqs=neqs, ip=ip)
end

@inline user_flux_gpu(q, qe, constants, lpert) = _atlantic_flux(q)

@inline function _atlantic_flux(q)
    φ, φu, φv, φw = q[1], q[2], q[3], q[4]
    u, v, w = _atlantic_uvel(φ, φu), _atlantic_uvel(φ, φv), _atlantic_uvel(φ, φw)
    p = 0.5*φ*φ
    return φu, φv, φw,
           φu*u+p, φu*v, φu*w,
           φv*u, φv*v+p, φv*w,
           φw*u, φw*v, φw*w+p
end
