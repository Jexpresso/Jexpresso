# Standalone MPI test. Run in an empty working directory with the GPU overlay.
using MPI, Test

const gpu = !("--cpu" in ARGS)
if gpu
    import CUDA, JACC
    CUDA.allowscalar(false)
end
using Jexpresso

MPI.Init()
const comm = MPI.COMM_WORLD
const rank = MPI.Comm_rank(comm)
const calls = zeros(Int, 2)
const allocs = zeros(Int, 2)
const bytes = zeros(Int, 2)
const warmup_allocs = Ref(0)
const warmup_bytes = Ref(0)
const root = dirname(dirname(pathof(Jexpresso)))
const jet = "--swsphere" in ARGS
const basin = jet ? "SWsphere" : "NorthAtlanticReducedGravity20S75N"
const source = joinpath(root, "problems", "ShallowWater", basin)
const level2 = "--amr-l2" in ARGS
const adaptive = level2 || "--amr" in ARGS
jet && level2 && error("Use --swsphere --amr for the Galewsky refinement test.")
const initial_level = level2 ? 1 : 0
const max_level = initial_level + 1
const steps = adaptive ? 8 : parse(Int, get(ENV, "SPHERE_STEPS", "100"))
const sizes = Int[]
const constrained = Ref(0)
const remote = Ref(0)
@assert steps >= 4 && steps % 4 == 0

# Separate stages that update DynSGS from regular RHS evaluations.
if gpu
    function Jexpresso._sphere_ode_rhs!(du::CUDA.CuArray, u::CUDA.CuArray,
                                        p::Jexpresso.St_sphere_jacc, t)
        idx = p.host.dsgs !== nothing && p.host.dsgs.due ? 1 : 2
        calls[idx] += 1
        nc = p.cache.nc
        if idx == 1 || (jet && (isempty(sizes) || last(sizes) != p.host.mesh.gnelem))
            push!(sizes, p.host.mesh.gnelem)
            rows = nc === nothing ? 0 : length(nc.source)
            halo = nc === nothing || nc.exchange === nothing ? 0 : length(nc.exchange.ids)
            println("JACC_STEP rank=$rank t=$t elements=$(last(sizes)) slots=$rows halo=$halo")
            remote[] = max(remote[], halo)
        end
        nc === nothing || (constrained[] += 1)
        CUDA.synchronize()
        before = copy(CUDA.alloc_stats)
        invoke(Jexpresso._sphere_ode_rhs!, Tuple{Any,Any,Jexpresso.St_sphere_jacc,Any}, du, u, p, t)
        CUDA.synchronize()
        diff = CUDA.alloc_stats - before
        if calls[idx] > (jet ? 5 : idx == 1 ? 1 : 4)
            allocs[idx] += diff.alloc_count
            bytes[idx] += diff.alloc_bytes
        else
            warmup_allocs[] += diff.alloc_count
            warmup_bytes[] += diff.alloc_bytes
        end
        return nothing
    end
end

if rank == 0
    deck = joinpath("problems", "ShallowWater", basin)
    mkpath(deck)
    mkpath("src")
    cp(joinpath(root, "src", "run.jl"), joinpath("src", "run.jl"))
    cp(joinpath(root, "problems", "drivers.jl"), joinpath("problems", "drivers.jl"))
    if jet
        symlink(joinpath(source, "cubed_sphere.msh"), joinpath(deck, "cubed_sphere.msh"))
    else
        symlink(joinpath(dirname(source), "SWsphere"), joinpath(dirname(deck), "SWsphere"))
    end
    for name in ("user_flux.jl", "user_bc.jl", "user_primitives.jl", "user_source.jl", "initialize.jl")
        cp(joinpath(source,name), joinpath(deck,name))
    end
    write(joinpath(deck, "user_inputs.jl"), """
        include($(repr(joinpath(source, "user_inputs.jl"))))
        const trial = user_inputs()
        @assert !trial[:lamr] && !get(trial, :linitial_refine, false) && trial[:tinit] == 0.0
        trial[:ljacc] = $gpu
        if $jet
            @assert trial[:lfilter] && trial[:lvisc] && trial[:Δt] == 30.0
            trial[:lcfl_dt] = false
            trial[:lpod] = $(!adaptive)
            trial[:pod_nsnapshots] = 4
            trial[:pod_nmodes] = 2
            trial[:pod_nmodes_plot] = 2
            trial[:pod_write_png] = false
            trial[:pod_write_vtk] = false
            trial[:loverwrite_output] = false
            trial[:gmsh_filename] = $(repr(joinpath(source, "cubed_sphere.msh")))
        else
            @assert !trial[:lcfl_dt] && trial[:Δt] == 500.0
        end
        if $adaptive
            trial[:lamr] = true
            trial[:amr_freq] = 2
            trial[:amr_depth_range] = $(jet ? 100.0 : 0.001)
            trial[:linitial_refine] = $(initial_level > 0)
            trial[:init_refine_lvl] = $initial_level
            trial[:amr_max_level] = $max_level
            trial[:Δt] = $(jet ? 30.0 : level2 ? 50.0 : 100.0)
        end
        trial[:tend] = trial[:Δt]*$steps
        trial[:ndiagnostics_outputs] = $(adaptive ? steps : 4)
        trial[:ndiagnostics_prints] = $(adaptive ? 1 : steps ÷ 4)
        user_inputs() = copy(trial)
    """)
end
MPI.Barrier(comm)
empty!(ARGS)
append!(ARGS, ["ShallowWater", basin])
mesh, q = Base.include(Jexpresso, abspath("src/run.jl"))
if gpu
    before = copy(CUDA.alloc_stats)
    control = JACC.zeros(Float64, 131072)
    CUDA.synchronize()
    detected = (CUDA.alloc_stats - before).alloc_bytes
    println("JACC_WARMUP rank=$rank calls=5 allocs=$(warmup_allocs[]) bytes=$(warmup_bytes[])")
    println("JACC_TEST rank=$rank uuid=$(CUDA.uuid(CUDA.device())) calls=$calls allocs=$allocs bytes=$bytes control=$detected")
    # CarpenterKennedy2N54 also evaluates the RHS once at each integrator initialization.
    windows = adaptive ? steps ÷ 2 : 1
    @test calls == (jet ? [0, 5*steps + windows] : [steps, 4*steps])
    if adaptive
        @test length(unique(sizes)) == (jet ? 2 : 4)
        @test MPI.Allreduce(constrained[], MPI.MAX, comm) == 5*(steps - 2) + (jet ? windows - 1 : 0)
        if MPI.Comm_size(comm) > 1
            @test MPI.Allreduce(remote[], MPI.MAX, comm) > 0
        end
    end
    @test control isa CUDA.CuArray && detected >= 1048576
    @test all(iszero, allocs) && all(iszero, bytes)
end
if adaptive
    @test mesh.gnelem > (jet ? 600 : 26968 * 4^initial_level)
    @test MPI.Allreduce(maximum(mesh.ad_lvl), MPI.MAX, comm) == max_level
end
@test all(isfinite, q.qn)
@test minimum(q.qn[:,1]) > 0
@test maximum(abs, q.qn[:,2:4]) > 0
@test all(iszero, q.qn[:,5])
