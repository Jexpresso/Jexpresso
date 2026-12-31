include(joinpath(@__DIR__, "exact.jl"))

function initialize(SD::NSD_2D, PT, mesh::St_mesh, inputs, OUTPUT_DIR::String, TFloat)
    println(" Initialize fields for 2D Helmholtz equation (oblique Laguerre face) ........................ ")
    qvars = ("u")
    q = define_q(SD, mesh.nelem, mesh.npoin, mesh.ngl, qvars, TFloat, inputs[:backend]; neqs=length(qvars))
    for ip = 1:mesh.npoin
        q.qn[ip,1] = oblique_exact(mesh.coords[1,ip], mesh.coords[2,ip])
        q.qe[ip,1] = q.qn[ip,1]     # exact solution, kept for comparison
    end
    println(" Initialize fields for 2D Helmholtz equation (oblique Laguerre face) ........................ DONE ")
    return q
end
