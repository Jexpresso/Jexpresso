# Build and run a case of problems/IncompNS without the driver's output, with some of
# its inputs overridden. Used by runtests_standalone.jl.
using Jexpresso, MPI, LinearAlgebra, Printf
const J = Jexpresso
MPI.Initialized() || MPI.Init()

const NRANKS = MPI.Comm_size(MPI.COMM_WORLD)
const RANK   = MPI.Comm_rank(MPI.COMM_WORLD)

quiet(f) = RANK == 0 && haskey(ENV, "INCOMP_TEST_VERBOSE") ? f() : redirect_stdout(f, devnull)

const _loaded = Ref("")

"params and solution vector of a case, ready for the time loop"
function setup_case(case; over...)
    dir = joinpath(pkgdir(J), "problems", "IncompNS", case)
    if _loaded[] != case
        for f in ("user_inputs", "initialize", "user_flux", "user_source", "user_bc", "user_primitives")
            Base.include(J, joinpath(dir, f * ".jl"))
        end
        _loaded[] = case
    end
    # globals that src/run.jl defines and the setup reads
    for (name, val) in ((:parsed_equations, "IncompNS"), (:parsed_equations_case_name, case),
                        (:user_input_file, joinpath(dir, "user_inputs.jl")), (:inputs, Dict{Symbol,Any}()))
        Core.eval(J, :($name = $val))
    end
    return Base.invokelatest(_setup, dir, over)
end

function _setup(dir, over)
    quiet() do
        inputs = Dict{Symbol,Any}(J.user_inputs())
        merge!(inputs, Dict{Symbol,Any}(over))
        inputs[:_case_dir] = dir
        inputs[:lwrite_initial] = false
        inputs[:diagnostics_at_times] = Float64[]
        J.mod_inputs_user_inputs!(inputs, RANK)
        inputs[:output_dir] = mktempdir()
        merge!(J.inputs, inputs)                 # parts of the setup read the module global
        distribute = J.je_partition(MPI.COMM_WORLD)
        sem, _ = J.sem_setup(inputs, NRANKS, distribute)
        qp = J.initialize(sem.mesh.SD, 0, sem.mesh, inputs, inputs[:output_dir], Float64)
        params, u = J.params_setup(sem, qp, inputs, inputs[:output_dir], Float64)
        (inputs, params, u)
    end
end

"""
Integrate a case through the ODE solver with rhs!, as time_loop! does but without its
callbacks: with its Float32 step, and a stop halfway like an output. Returns the final state (npoin, neqs), its pressure, and the params.
"""
function run_incomp(case; over...)
    i, p, u = setup_case(case; over...)
    return Base.invokelatest(integrate, i, p, u)
end

function integrate(i, p, u; tend = i[:tend], tstops = [0.5tend])
    prob = J.ODEProblem(J.rhs!, u, (0.0, Float64(tend)), p)
    sol = J.solve(prob, i[:ode_solver]; dt = Float32(i[:Δt]), adaptive = false, tstops = tstops, save_everystep = false, save_start = false)
    v = sol.u[end]
    quiet(() -> J.ins_before_output!(v, p, Float64(tend)))
    return reshape(copy(v), :, p.neqs), copy(p.ins.pout), p
end

"""Mass-weighted RMS errors (velocity, pressure) against params.qp.qe, whose last column is
the pressure. The pressure error is taken up to a constant when there is no outlet."""
function errors(q, pr, params)
    s = params.ins
    g, di, nd, qe = s.g, s.g.inner, s.g.nd, params.qp.qe
    vol = J.ins_dot(di, g.M, s.one)
    eu2 = 0.0
    for c = 1:nd
        e = (q[:, 1+c] .- qe[:, 1+c]) ./ params.qp.qe[:, 1]
        eu2 += J.ins_dot(di, e, g.M .* e)
    end
    ep = pr .- qe[:, end]
    s.bc.has_p || (ep .-= J.ins_dot(di, ep, g.M)/vol)
    return sqrt(eu2/vol), sqrt(J.ins_dot(di, ep, g.M .* ep)/vol)
end
