# Spherical shallow water with JACC

Use one GPU per MPI rank for either a fixed mesh or dynamic AMR. Set
`:ljacc => true` in the case inputs. Keep `:backend` at its CPU default
for FP64 mesh setup. Leave `:ljacc => false` for CPU and CPU MPI runs.
For a cluster, follow [Multi-GPU runs across nodes](#multi-gpu-runs-across-nodes)
before creating the GPU environment.

| Case | Time integration and physics | Launch guide |
|---|---|---|
| SWsphere | CarpenterKennedy2N54, constant momentum diffusion, modal filter and tangential projection | [Galewsky jet](../problems/ShallowWater/SWsphere/README.md#one-or-two-nvidia-gpus) |
| NorthAtlanticReducedGravity20S75N | SSPRK54, domain DynSGS, seasonal wind, coastal walls and conservative wet/dry limiting | [North Atlantic](../problems/ShallowWater/NorthAtlanticReducedGravity20S75N/README.md#one-or-two-nvidia-gpus) |

The solver selects kernels from the active physics. A new case needs
four FP64 total variables `(φ, φu, φv, φw)`, the spare fifth column and
device-compatible `user_flux_gpu` and `user_source_gpu` functions. Sources
must be pointwise. The solver supports constant diffusion, DynSGS with
domain, rank or element norms, and inviscid runs. Rank-local norms
depend on the partition. Use domain or element norms to compare across
rank counts. For a custom case, follow the signatures in the SWsphere
[flux](../problems/ShallowWater/SWsphere/user_flux.jl) and
[source](../problems/ShallowWater/SWsphere/user_source.jl) hooks.
The flux returns the three Cartesian components for each of the four
equations in order. The source returns one value per equation.

For saved fields, see [restart on a new partition](sphere_restart.md).
[Validation and performance](src/features/performance.md) separates fixed-grid
timing from the dynamic AMR checks.

## Environment

Run these commands on the GPU host from a Jexpresso checkout. Point
`JEGEOM` to an installed JeGeom.jl source tree. The GPU environment is
separate so the normal CPU installation does not need CUDA. This example
uses Julia 1.11.5, JACC 1.5.1, CUDA.jl 5.8.5 and MPI.jl 0.20.22. The
CUDA 5 configuration works with LinearOperators 2.11 and PrettyTables 2.4.

```bash
export JEGEOM=/path/to/JeGeom.jl
export JE_ROOT="$PWD"
export JE_GPU="$(mktemp -d)"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cat > "$JE_GPU/LocalPreferences.toml" <<'PREFS'
[JACC]
backends = ["threads", "cuda"]
default_backend = "cuda"
PREFS
julia --startup-file=no --project="$JE_GPU" -e '
    using Pkg
    Pkg.develop([PackageSpec(path=ENV["JE_ROOT"]), PackageSpec(path=ENV["JEGEOM"])])
    Pkg.add([PackageSpec(name="CUDA", version="5.8.5"),
             PackageSpec(name="JACC", version="1.5.1"),
             PackageSpec(name="MPI", version="0.20.22")]; preserve=Pkg.PRESERVE_NONE)
    Pkg.instantiate()
'
```

The measured configuration also sets `compat = false` under
`[CUDA_Driver_jll]` to use the host driver. Expose the same ordered
set of GPUs to all local ranks. Each process selects the device corresponding to its rank in the
node's shared-memory communicator. The code rejects oversubscription.

For example, launch the North Atlantic case from the checkout. Check
`:tend` first because the production input requests a 40-year spin-up.

```bash
julia --startup-file=no --project="$JE_GPU" -e '
    using MPI
    code = "import CUDA; using Jexpresso; Jexpresso.run_case(\"ShallowWater\", \"NorthAtlanticReducedGravity20S75N\")"
    run(`$(MPI.mpiexec()) -n 2 $(Base.julia_cmd()) --startup-file=no --project=$(dirname(Base.active_project())) -e $code`)
'
```

Give each rank access to CPU cores local to its GPU. On a dual-socket
Xeon Gold 6258R host with two RTX 3090s, allowing four physical cores per
rank worked better than pinning all its threads to one core. Julia and
BLAS each used one thread. Check the device topology and rank affinity
on the target system before comparing throughput.

## Multi-GPU runs across nodes

**Validation status.** The CPU, single-GPU and two-GPU checks used one
host. This two-node example is a launch template. Cross-node execution
and scaling remain untested.

Use one MPI rank per GPU. Jexpresso numbers devices from 1 on each
node using the rank in the MPI shared-memory communicator. Both ranks
on a node must see the same ordered list of allocated GPUs. Leave
`CUDA_VISIBLE_DEVICES` to the scheduler. A one-GPU mask per task
prevents the second local rank from selecting device 2. MPI exchanges
use host buffers, so CUDA-aware MPI is optional.

### Prepare the shared environment

This example assumes [Slurm with PMIx direct launch](https://docs.open-mpi.org/en/v5.0.x/launching-apps/slurm.html)
and a compatible site Open MPI. Load the site's Julia, CUDA and MPI
modules. Check that `srun --mpi=list` includes `pmix`. Use the same
modules and absolute paths on every node. The checkout, JeGeom source,
GPU project, case inputs and output directory must be accessible to all
ranks. Make Julia packages and artifacts available on each node.

Follow [Environment](#environment) once. For a shared home directory,
replace the `JE_GPU` assignment with
`export JE_GPU="$(mktemp -d "$HOME/je-gpu.XXXXXXXX")"` before creating
the project. Configure [MPI.jl](https://juliaparallel.org/MPI.jl/stable/configuration/)
in that GPU project and restart Julia after changing preferences.

```bash
julia --startup-file=no --project="$JE_GPU" -e '
    using Pkg
    Pkg.add("MPIPreferences"; preserve=Pkg.PRESERVE_ALL)
    using MPIPreferences
    MPIPreferences.use_system_binary()'
julia --startup-file=no --project="$JE_GPU" -e '
    using Pkg
    Pkg.instantiate()
    Pkg.precompile()'
```

Check that MPI.jl and JeGeom's p4est use the same MPI library as the
site launcher. Follow [the MPI checks](../INSTALL.md#54-verify-the-binding)
with `--project="$JE_GPU"` throughout.

### Launch two nodes with two GPUs each

Set `:ljacc => true` in the selected case. Start with a short `:tend`,
especially for the North Atlantic spin-up. For [dynamic AMR](#dynamic-refinement),
use the same launch command and change only the case inputs.

Save the following as `sphere.sbatch`. Add the account, partition and
time limit required by your cluster. The [Slurm GPU binding options](https://slurm.schedmd.com/srun.html)
below leave device selection to Jexpresso.

```bash
#!/bin/bash
#SBATCH --nodes=2
#SBATCH --ntasks=4
#SBATCH --ntasks-per-node=2
#SBATCH --gpus-per-node=2
#SBATCH --cpus-per-task=4

set -eu
cd "$JE_ROOT"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
launch=(srun --mpi=pmix --gpu-bind=none --label --kill-on-bad-exit=1)
"${launch[@]}" julia --startup-file=no --project="$JE_GPU" -e '
    import CUDA, MPI
    MPI.Init()
    world = MPI.COMM_WORLD
    rank = MPI.Comm_rank(world)
    node = MPI.Comm_split_type(world, MPI.COMM_TYPE_SHARED, rank)
    i = MPI.Comm_rank(node) + 1
    devices = collect(CUDA.devices())
    @assert MPI.Comm_size(world) == parse(Int, ENV["SLURM_NTASKS"])
    @assert MPI.Comm_size(node) == 2 && length(devices) == 2
    println("host=$(MPI.Get_processor_name()) rank=$rank device=$i uuid=$(CUDA.uuid(devices[i]))")
    MPI.free(node)'

"${launch[@]}" julia --startup-file=no --project="$JE_GPU" -e '
    import CUDA
    using Jexpresso
    Jexpresso.run_case("ShallowWater", ENV["JE_CASE"])'
```

Submit **one** case from the checkout with `JE_ROOT` and `JE_GPU` still
exported. Use a fresh output directory or save earlier results first.

```bash
export JE_CASE=SWsphere
# For the basin, use this assignment instead.
# export JE_CASE=NorthAtlanticReducedGravity20S75N
sbatch --export=ALL sphere.sbatch
```

The first job step checks the MPI world and GPU visibility. Expect
four ranks across two hostnames, with device IDs 1 and 2 and distinct
GPU UUIDs on each host. The solver then prints `JACC shell rank=...`
for each rank. If the site requires a different launcher, adapt both
job steps together. Use one launcher per step and avoid nesting
`MPI.mpiexec()` inside `srun`.

## Dynamic refinement

For SWsphere, use the [short AMR input](../problems/ShallowWater/SWsphere/README.md#adaptive-mesh-refinement)
and set `:ljacc => true`. Disable POD and use a fixed time step. Each
element is marked using the range of layer depth at its nodes.

In the North Atlantic input file, set `adaptive = true` and `:ljacc => true`.
Keep `:lcfl_dt => false`. The deck computes the fixed time step from the
maximum level. `lvl` controls the initial uniform refinement. For a short
test that triggers mesh changes, use the standalone AMR regression below.

JeGeom and MPI handle marking, refinement, coarsening and repartitioning
on the host. At each mesh change Jexpresso transfers the state, reference
fields and any DynSGS histories using the same interpolation and projection
as the CPU run. Volume correction uses Kahan compensated summation on
each rank before the MPI mass reduction. This limits the effect of local
summation order on the ratio of pre- and post-adaptation volumes. The solver
rebuilds the device arrays, wall data, wind and communication buffers
on the new partition. An unchanged mesh reuses the JACC cache across time windows.
Keep the matching forest and VTK files together for [restart](sphere_restart.md).

The GPU constraint operators use the interpolation rows and inverse
constrained mass from the host mesh. Each rank includes the ancestors of
its local interface nodes and the descendants needed for residuals.
Only remote dependencies pass through the host MPI assembler. After
ordinary DSS the device folds fine residuals onto coarse nodes in reverse
dependency order, applies the constrained inverse mass and interpolates
back to the fine side. The conservative limiter uses this same operation
for corrections. After each stage, the device interpolates the constrained
state after wall treatment and projects the momentum onto the sphere.
Each destination has a single writer, including corners shared by several
edges.

## Execution and memory

The solver builds a JACC cache for each mesh. OrdinaryDiffEq advances
the device state using the same algorithm as the CPU. The modal filter
uses the source and residual work arrays for two tensor-product passes,
followed by mass-weighted assembly and projection. With DynSGS enabled,
the first RHS of a step computes the coefficient from surface divergence,
the active forcing and BDF2 history. Later stages reuse the coefficient.
The step limiter advances both history fields on the device.

Stochastic forcing requires a fixed mesh. The host draws and normalizes
one field per step using the CPU random number stream. It uploads the
field to an existing device buffer. Every RK stage applies that field on the GPU.
POD on a fixed mesh uses host snapshots at the requested sampling times.

The mesh cache stores one linear index per element node. Assembly
reads each index once, sums all four residuals in a fixed order and
writes the spare RHS column as zero in the same pass. Each rank packs
only shared rows into four-column buffers for the existing MPI assembler.
The mass scaling follows the owner reduction and return.
This works without CUDA-aware MPI. Diagnostics and VTK
output read the state back to the host. With DynSGS, `mu_dsgs` is the
maximum incident element viscosity at each node across all ranks.

The cache holds a launch specification for each grid size. All launches
use the integration task's CUDA stream, with no dynamic shared memory.
Dependent kernels run in stream order. The solver synchronizes before
reading partials, exchanging shared rows or copying output to the host.
Keep the integration on the task that created the cache.

The limiter, projection and DynSGS statistics first use up to 32,768
threads with strided work. A second device pass combines columns by
sum, minimum or maximum in a fixed order. Only the compact buffer of up
to 1,024 rows and six FP64 columns is copied back. The extra device
workspace holds at most 32,768 × 5 FP64 values (1.25 MiB) per rank.
The six domain means retain their original summation order. Sums of
viscosity and redistributed water can differ in the last bits because
the two passes group terms differently.

## Fixed-mesh regression

To test SWsphere instead of the basin in either regression below, export
`JE_CASE=SWsphere` before running the block. Unset `JE_CASE` to restore
the default. The jet test uses 30 s steps, the modal filter and constant
viscosity. It also samples POD on the fixed grid.

The test builds a short input deck in a fresh directory for each launch.
It runs 100 steps (500 s per step for the basin) and writes the initial
state and four solution frames. Run the commands below with the GPU
environment above and two available devices.

```bash
export JE_CASE="${JE_CASE:-NorthAtlanticReducedGravity20S75N}"
extra=""
if [ "$JE_CASE" = SWsphere ]; then extra=--swsphere; fi
export JE_RUN="$(mktemp -d)"

for job in cpu1 gpu1 gpu2; do
    mkdir "$JE_RUN/$job"
    (cd "$JE_RUN/$job" && JE_JOB=$job julia --startup-file=no --project="$JE_GPU" -e '
        using MPI
        job = ENV["JE_JOB"]
        ranks = job == "gpu2" ? 2 : 1
        flags = job == "cpu1" ? ["--cpu"] : String[]
        ENV["JE_CASE"] == "SWsphere" && push!(flags, "--swsphere")
        script = joinpath(ENV["JE_ROOT"], "test", "test_sphere_jacc.jl")
        run(`$(MPI.mpiexec()) -n $ranks $(Base.julia_cmd()) --startup-file=no --project=$(dirname(Base.active_project())) $script $flags`)
    ') || exit 1
done
out=output/ShallowWater/$JE_CASE
julia --startup-file=no --project="$JE_GPU" "$JE_ROOT/test/check_sphere_restart.jl" $extra --jacc \
    "$JE_RUN/cpu1/$out"/output-* "$JE_RUN/gpu1/$out"/output-* "$JE_RUN/gpu2/$out"/output-*
julia --startup-file=no --project="$JE_GPU" "$JE_ROOT/test/test_sphere_wetdry.jl" --jacc
```

The comparator aligns each element by its global ID and checks all
nodal values. It compares the physical and conservative fields, plus
vorticity for SWsphere or both histories and viscosity for the basin.
The wet/dry test covers a dry shared point, a fast film, velocity caps
and reductions with uneven group sizes.

The test samples CUDA.jl allocation counts and bytes around each full
RHS call, including any DynSGS update and MPI exchange. Each rank
reports the first five calls separately in `JACC_WARMUP`. `JACC_TEST`
checks that all subsequent calls allocate zero device bytes.
The basin test measures 99 coefficient updates and 396 reuse
calls per rank. CarpenterKennedy2N54 evaluates the RHS once during
initialization and five times per step, leaving 496 post-warm-up calls per
rank on the jet. A separate 1 MiB allocation checks the counter. This
measurement excludes solver setup, stage limiters, integrator internals, host
allocations, driver internals and output. The synchronization used for
this test affects timing.

## Dynamic AMR regression

Run in a fresh directory with the same environment. The regression uses
eight steps and checks for adaptation every two steps up to level one.
The basin uses 100 s steps and a depth threshold of 0.001 m. The jet
uses 30 s steps and a depth threshold of 100 m. These settings exercise the
interface kernels and transfers in a short run.

```bash
export JE_CASE="${JE_CASE:-NorthAtlanticReducedGravity20S75N}"
extra=""
if [ "$JE_CASE" = SWsphere ]; then extra=--swsphere; fi
export JE_RUN="$(mktemp -d)"

for job in cpu1 gpu1 gpu2; do
    mkdir "$JE_RUN/$job"
    (cd "$JE_RUN/$job" && JE_JOB=$job julia --startup-file=no --project="$JE_GPU" -e '
        using MPI
        job = ENV["JE_JOB"]
        ranks = job == "gpu2" ? 2 : 1
        flags = job == "cpu1" ? ["--cpu", "--amr"] : ["--amr"]
        ENV["JE_CASE"] == "SWsphere" && push!(flags, "--swsphere")
        script = joinpath(ENV["JE_ROOT"], "test", "test_sphere_jacc.jl")
        run(`$(MPI.mpiexec()) -n $ranks $(Base.julia_cmd()) --startup-file=no --project=$(dirname(Base.active_project())) $script $flags`)
    ') || exit 1
done
out=output/ShallowWater/$JE_CASE
julia --startup-file=no --project="$JE_GPU" "$JE_ROOT/test/check_sphere_restart.jl" $extra --jacc-amr \
    "$JE_RUN/cpu1/$out"/output-* "$JE_RUN/gpu1/$out"/output-* "$JE_RUN/gpu2/$out"/output-*
```

The check compares all nine forests and their corresponding fields.
The RHS allocation check includes the first call after every adaptation.
To exercise nested interfaces and a partition with no local constraints,
run `test/test_sphere_amr.jl --jacc` on one and two ranks.
