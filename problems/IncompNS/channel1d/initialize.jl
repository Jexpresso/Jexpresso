# With inflow U(t) and body force f = cos(πx), ρ dU/dt = -∂p/∂x + ρ f and p(1) = 0 give
#   u = U(t),   p = ρ [U'(t) (1 - x) + sin(πx)/π].       ins_exact returns (p, u)
ch1_U(t) = 1 + 0.5*sin(2π*t)
ins_exact(x, t, ρ, ν) = (ρ*(π*cos(2π*t)*(1 - x) + sin(π*x)/π), ch1_U(t))

function initialize(SD::NSD_1D, PT, mesh::St_mesh, inputs, OUTPUT_DIR::String, TFloat)
    qvars    = ["ρ", "ρu"]
    qoutvars = ["ρ", "u", "p"]
    q = define_q(SD, mesh.nelem, mesh.npoin, mesh.ngl, qvars, TFloat, inputs[:backend];
                 neqs = length(qvars), qoutvars = qoutvars)
    ρ = get(inputs, :rho0, 1.0); ν = inputs[:μ][2]/ρ
    for ip = 1:mesh.npoin
        x = mesh.coords[1, ip]
        q.qn[ip, 1] = ρ
        q.qe[ip, 1] = ρ
        q.qn[ip, 2:2] .= ρ .* ins_exact(x, 0.0, ρ, ν)[2:2]
        e = ins_exact(x, inputs[:tend], ρ, ν)       # exact solution at :tend, pressure last
        q.qe[ip, 2:2] .= ρ .* e[2:2]
        q.qe[ip, 3] = e[1]
    end
    return q
end
