# u = -cos x sin y F,  v = sin x cos y F,  p = -ρ/4 (cos 2x + cos 2y) F²,  F = exp(-2νt)
function ins_exact(x, y, t, ρ, ν)
    F = exp(-2ν*t)
    return (-0.25ρ*(cos(2x) + cos(2y))*F^2, -cos(x)*sin(y)*F, sin(x)*cos(y)*F)
end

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
        q.qn[ip, 2:3] .= ρ .* ins_exact(x, y, 0.0, ρ, ν)[2:3]
        e = ins_exact(x, y, inputs[:tend], ρ, ν)       # exact solution at :tend, pressure last
        q.qe[ip, 2:3] .= ρ .* e[2:3]
        q.qe[ip, 4] = e[1]
    end
    return q
end
