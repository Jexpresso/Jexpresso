# Starts at rest; the lid moves impulsively.
function initialize(SD::NSD_2D, PT, mesh::St_mesh, inputs, OUTPUT_DIR::String, TFloat)
    qvars    = ["ρ", "ρu", "ρv"]
    qoutvars = ["ρ", "u", "v", "p"]
    q = define_q(SD, mesh.nelem, mesh.npoin, mesh.ngl, qvars, TFloat, inputs[:backend];
                 neqs = length(qvars), qoutvars = qoutvars)
    ρ = get(inputs, :rho0, 1.0)
    for ip = 1:mesh.npoin
        q.qn[ip, 1] = ρ
        q.qe[ip, 1] = ρ
    end
    return q
end
