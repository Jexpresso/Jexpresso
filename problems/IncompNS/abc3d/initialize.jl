# ∇×u = π u, so u·∇u = ∇(|u|²/2) and the flow decays without changing shape:
#   u = U(x) exp(-νπ²t),   p = -ρ|u|²/2 + const
const ABC_NU = Ref(0.0)      # for user_bc.jl

function ins_exact(x, y, z, t, ρ, ν)
    A, B, C = 1.0, 0.8, 0.6
    F = exp(-ν*π^2*t)
    u = (A*sinpi(z) + C*cospi(y))*F
    v = (B*sinpi(x) + A*cospi(z))*F
    w = (C*sinpi(y) + B*cospi(x))*F
    return (-0.5ρ*(u^2 + v^2 + w^2), u, v, w)
end

function initialize(SD::NSD_3D, PT, mesh::St_mesh, inputs, OUTPUT_DIR::String, TFloat)
    qvars    = ["ρ", "ρu", "ρv", "ρw"]
    qoutvars = ["ρ", "u", "v", "w", "p"]
    q = define_q(SD, mesh.nelem, mesh.npoin, mesh.ngl, qvars, TFloat, inputs[:backend];
                 neqs = length(qvars), qoutvars = qoutvars)
    ρ = get(inputs, :rho0, 1.0); ν = inputs[:μ][2]/ρ
    ABC_NU[] = ν
    for ip = 1:mesh.npoin
        x, y, z = mesh.coords[1, ip], mesh.coords[2, ip], mesh.coords[3, ip]
        q.qn[ip, 1] = ρ
        q.qe[ip, 1] = ρ
        q.qn[ip, 2:4] .= ρ .* ins_exact(x, y, z, 0.0, ρ, ν)[2:4]
        e = ins_exact(x, y, z, inputs[:tend], ρ, ν)       # exact solution at :tend, pressure last
        q.qe[ip, 2:4] .= ρ .* e[2:4]
        q.qe[ip, 5] = e[1]
    end
    return q
end
