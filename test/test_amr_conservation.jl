# Run with mpiexecjl -n 2 julia --project=. test/test_amr_conservation.jl to exercise repartitioning.
using Test, LinearAlgebra, MPI
import Jexpresso as JE

const deck = joinpath(@__DIR__, "CI-runs", "CompEuler", "3d_amr")
MPI.Initialized() || MPI.Init()
@eval JE begin
    global comm = MPI.COMM_WORLD
    global rank = MPI.Comm_rank(comm)
    global nparts = MPI.Comm_size(comm)
    parsed_equations = "CompEuler"
    parsed_equations_case_name = "3d_amr"
    user_input_file = joinpath($deck, "user_inputs.jl")
end
for file in ("user_inputs", "user_flux", "user_source", "user_bc", "initialize", "user_primitives")
    Base.include(JE, joinpath(deck, file * ".jl"))
end

function element_weights(p)
    # Use element weights once, before the hanging-node gather.
    mesh = p.mesh
    n = Int(mesh.ngl)
    Me = zeros(n^3, n^3, mesh.nelem)
    JE.build_mass_matrix!(Me, mesh.SD, p.QT, p.basis.ψ, p.ω, mesh.nelem,
                          p.metrics.Je, mesh.Δx, n-1, n-1, Float64)
    w = zeros(mesh.npoin)
    JE.DSS_mass!(w, mesh.SD, p.QT, Me, mesh.connijk, mesh.nelem, mesh.npoin, n-1, Float64)
    return w
end

function mass_budget(p, u, w)
    local_totals = [sum(w), dot(w, view(u, 1:p.mesh.npoin)), p.mesh.nelem]
    return MPI.Allreduce(local_totals, +, JE.get_mpi_comm())
end

function projection_budget(p, w)
    # A constant field hides double counting at shared periodic corners.
    q = reshape(1.0 .+ 0.5 .* sin.(p.mesh.ip2gip), :, 1)
    before = dot(w, vec(q))
    JE._ncm_project!(q, 1, JE._schur_ncmats(p), p, p.g_dss_cache, p.vaux)
    return MPI.Allreduce([before, dot(w, vec(q))], +, JE.get_mpi_comm())
end

function check_coarsening(mesh, model, sem, inputs, w)
    # Continuous Q2 bubbles project to different traces on adjacent coarse cells.
    q = zeros(mesh.npoin, 2)
    q[:, 2] .= 1
    flags = fill(JE.TInt(JE.nothing_flag), mesh.nelem)
    b = 1 .- sem.ξ.^2
    for e in 1:mesh.nelem
        mesh.ad_lvl[e] > 0 || continue
        flags[e] = JE.coarsen_flag
        for k in 2:mesh.ngl-1, j in 2:mesh.ngl-1, i in 2:mesh.ngl-1
            q[mesh.connijk[e,i,j,k], 1] = b[i]*b[j]*b[k]
        end
    end
    coarse, _, v = JE.sem_setup(inputs, sem.nparts, sem.distribute, flags, model,
                                 mesh, sem.interp, sem.project, q)
    comm = JE.get_mpi_comm()
    before = MPI.Allreduce(dot(w, view(q, :, 1)), +, comm)
    after = MPI.Allreduce(dot(element_weights(coarse), view(v, :, 1)), +, comm)
    @test coarse.mesh.gnelem < mesh.gnelem
    @test before > 0
    @test after ≈ before rtol=1e-12
    @test MPI.Allreduce(maximum(abs, v[:, 2] .- 1), MPI.MAX, comm) < 1e-12
end

function run_amr(distribute, output)
    comm = JE.get_mpi_comm()
    inputs = JE.user_inputs()
    inputs[:_case_dir] = deck
    inputs[:output_dir] = output
    inputs[:outformat] = "hdf5"
    inputs[:diagnostics_at_times] = Float64[]  # Check the returned state without writing checkpoints.
    inputs[:lwrite_initial] = false
    # Matrix assembly and regridding use the case globals set by run.jl.
    @eval JE begin
        global inputs = $inputs
        global OUTPUT_DIR = $output
    end
    JE.mod_inputs_user_inputs!(inputs, MPI.Comm_rank(comm))
    @assert inputs[:SOL_VARS_TYPE] isa JE.TOTAL
    sem, model = JE.sem_setup(inputs, MPI.Comm_size(comm), distribute)
    qp = JE.initialize(sem.mesh.SD, 0, sem.mesh, inputs, output, Float64)
    p, u = JE.params_setup(sem, qp, inputs, output, Float64, JE.build_tspan(inputs, Float64))
    # A periodic copy must receive the same projected value as its owner.
    constant = ones(p.mesh.npoin, 1)
    JE._ncm_project!(constant, 1, JE._schur_ncmats(p), p, p.g_dss_cache, p.vaux)
    @test MPI.Allreduce(maximum(abs, constant .- 1), MPI.MAX, comm) < 1e-12
    before = mass_budget(p, u, element_weights(p))
    sol = JE.time_loop!(inputs, p, u, model)
    weights = element_weights(sol.prob.p)
    after = mass_budget(sol.prob.p, last(sol.u), weights)
    projected = projection_budget(sol.prob.p, weights)
    if MPI.Comm_rank(comm) == 0
        projection_drift = (projected[2]-projected[1])/projected[1]
        @info "AMR mass balance" before after relative_drift=(after[2]-before[2])/before[2] projection_drift
    end
    @testset "3D AMR coarsening" begin
        check_coarsening(sol.prob.p.mesh, model, sem, inputs, weights)
    end
    return before, after, last(sol.t), inputs[:tend], projected
end

cd(dirname(@__DIR__)) do
    let distribute = JE.je_partition(JE.get_mpi_comm())
        mktempdir() do output
            before, after, t, tend, projected = run_amr(distribute, output)
            @testset "3D AMR mass conservation" begin
                @test t ≈ tend
                @test after[3] > before[3]
                @test before[1] > 0 && before[2] > 0
                @test after[1] ≈ before[1] rtol=1e-12
                @test after[2] ≈ before[2] rtol=1e-12
                @test projected[2] ≈ projected[1] rtol=1e-12
            end
        end
    end
end
