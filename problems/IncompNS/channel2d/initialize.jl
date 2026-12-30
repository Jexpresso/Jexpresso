# Half channel: no slip at y = -1, symmetry (free slip) at y = 1, p = 0 at the outlet x = 1.
ch2_u(y) = (y + 1)*(3 - y)/4                       # maximum 1 at y = 1
ins_exact(x, y, t, ρ, ν) = (0.5ρ*ν*(1 - x), ch2_u(y), 0.0)   # steady: ∂p/∂x = μ u'' = -μ/2

# Starts at rest.
function initialize(SD::NSD_2D, PT, mesh::St_mesh, inputs, OUTPUT_DIR::String, TFloat)
    qvars    = ["ρ", "ρu", "ρv"]
    qoutvars = ["ρ", "u", "v", "p"]
    q = define_q(SD, mesh.nelem, mesh.npoin, mesh.ngl, qvars, TFloat, inputs[:backend];
                 neqs = length(qvars), qoutvars = qoutvars)
    ρ = get(inputs, :rho0, 1.0); ν = inputs[:μ][2]/ρ
    for ip = 1:mesh.npoin
        x, y = mesh.coords[1, ip], mesh.coords[2, ip]
        q.qn[ip, 1] = ρ
        q.qe[ip, 1] = ρ
        e = ins_exact(x, y, inputs[:tend], ρ, ν)       # exact solution at :tend, pressure last
        q.qe[ip, 2:3] .= ρ .* e[2:3]
        q.qe[ip, 4] = e[1]
    end
    return q
end
