include(joinpath(@__DIR__, "exact.jl"))
function initialize(SD::NSD_2D, PT, mesh::St_mesh, inputs, OUTPUT_DIR::String, TFloat)
    qvars = ("u")
    q = define_q(SD, mesh.nelem, mesh.npoin, mesh.ngl, qvars, TFloat, inputs[:backend]; neqs=length(qvars))
    for ip = 1:mesh.npoin
        q.qn[ip,1] = u_exact(mesh.x[ip], mesh.y[ip])
        q.qe[ip,1] = u_exact(mesh.x[ip], mesh.y[ip])
    end
    return q
end
