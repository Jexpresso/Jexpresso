# At rest, with the temperature of pure conduction.
function initialize(SD::NSD_2D, PT, mesh::St_mesh, inputs, OUTPUT_DIR::String, TFloat)
    qvars    = ["ρ", "ρu", "ρv", "ρT"]
    qoutvars = ["ρ", "u", "v", "T", "p"]
    q = define_q(SD, mesh.nelem, mesh.npoin, mesh.ngl, qvars, TFloat, inputs[:backend];
                 neqs = length(qvars), qoutvars = qoutvars)
    for ip = 1:mesh.npoin
        q.qn[ip, 1] = 1.0
        q.qn[ip, 4] = 1.0 - mesh.x[ip]
        q.qe[ip, 1] = 1.0
        q.qe[ip, 4] = 1.0 - mesh.x[ip]
    end
    return q
end
