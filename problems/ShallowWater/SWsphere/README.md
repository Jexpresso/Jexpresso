# SWsphere — the Galewsky jet on a cubed sphere

This case solves the shallow water equations for the barotropically
unstable jet of Galewsky et al. (2004) using the formulation of Marras,
Kopera & Giraldo (2015). The default run uses continuous Galerkin spectral
elements (`:nop => 5`) on a fixed [600-element grid](cubed_sphere.msh).
`CarpenterKennedy2N54()` advances the solution for six simulated days.
A projection keeps momentum tangent to the sphere.

## Run it

Follow [steps 1–3 of the installation guide](../../../INSTALL.md) with
Julia 1.11. Run the commands from the Jexpresso root in a fresh Julia
session. The grid ships with the case. Restart Julia after pulling
changes so `run_case` loads the updated solver as well as the case files.

Choose a first run in [user_inputs.jl](user_inputs.jl).

| Goal | Settings |
|---|---|
| Inspect the grid | Set `:lgrid_only => true`. This takes precedence over `:linit_only`. |
| Inspect the initial jet | Set `:linit_only => true` and leave `:lgrid_only` off. |
| Run the six-day benchmark | Leave both flags at their default `false`. |
| Try eight steps with local refinement | Follow [Adaptive mesh refinement](#adaptive-mesh-refinement) before launching. |

### On the CPU

Leave `:ljacc => false` for both serial and MPI runs.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
julia --project=. -e 'using Jexpresso; Jexpresso.run_case("ShallowWater", "SWsphere")'
```

### In parallel

Use one Julia thread per rank. MPI.jl supplies the launcher for this
four-rank CPU run.

```bash
julia --project=. -e '
    using MPI
    code = "using Jexpresso; Jexpresso.run_case(\"ShallowWater\", \"SWsphere\")"
    run(`$(MPI.mpiexec()) -n 4 $(Base.julia_cmd()) --project=. -e $code`)'
```

### One or two NVIDIA GPUs

Set `:ljacc => true` and [set up JACC](../../../docs/sphere_jacc.md#environment).
Import CUDA before loading Jexpresso. Time integration and hanging-node
constraints run on the GPU. Mesh adaptation, state transfer and MPI
exchange use the host.

For one GPU, select the device with `CUDA_VISIBLE_DEVICES`.

```bash
CUDA_VISIBLE_DEVICES=0 julia --project="$JE_GPU" -e '
    import CUDA
    using Jexpresso
    Jexpresso.run_case("ShallowWater", "SWsphere")'
```

For two GPUs, use one MPI rank per GPU.

```bash
CUDA_VISIBLE_DEVICES=0,1 julia --project="$JE_GPU" -e '
    using MPI
    env = ENV["JE_GPU"]
    code = "import CUDA; using Jexpresso; Jexpresso.run_case(\"ShallowWater\", \"SWsphere\")"
    run(`$(MPI.mpiexec()) -n 2 $(Base.julia_cmd()) --project=$env -e $code`)'
```

### Multiple nodes

See [Multi-GPU runs across nodes](../../../docs/sphere_jacc.md#multi-gpu-runs-across-nodes)
for a two-node Slurm example with `JE_CASE=SWsphere`. Only single-node
GPU runs have been validated.

## Initial refinement

For one uniform refinement, add `:linitial_refine => true` and
`:init_refine_lvl => 1` to [user_inputs.jl](user_inputs.jl) and leave
`:lamr` off. Each quadrilateral splits into four, giving 2,400 elements
for the entire run. To change the base resolution, see
[Regenerate the grid](../../../docs/swsphere.md#regenerate-the-grid).

## Adaptive mesh refinement

The case ships with a depth-range indicator. To try eight steps on the
CPU or GPU, update these entries in [user_inputs.jl](user_inputs.jl).
Use a fixed time step and disable POD. **Checking every two steps is
only for this short test.**

```julia
:lamr                 => true,
:amr_max_level        => 1,
:amr_freq             => 2,
:amr_depth_range      => 100.0,
:coarsen_depth_range  => 25.0,
:lcfl_dt              => false,
:Δt                   => 30.0,
:tend                 => 240.0,
:ndiagnostics_outputs => 8,
:ndiagnostics_prints  => 1,
:lpod                 => false,
```

Run one of the commands above. Look for
`Shell AMR` at 60, 120 and 180 s. The first check changes the mesh from
600 to 840 elements. The next two leave it at 840.

### Adjust the marking rule and frequency

| Input | Effect in the example |
|---|---|
| `:amr_depth_range` | Refine above 100 m. Lower it to 50 m to mark more elements. |
| `:coarsen_depth_range` | Request coarsening below 25 m. Raise it to 40 m to coarsen sooner. All four siblings must qualify. |
| `:amr_max_level` | Cap refinement at level 1. The callback preserves the initial level as a lower bound. |
| `:amr_freq` | Check every N steps, independently of output. The first check follows `:amr_start_time` plus one interval. |

The indicator uses the range of nodal geopotential divided by gravity.
For a different indicator, edit `user_sphere_adapt_flags!` in
[initialize.jl](initialize.jl) and keep the [level checks](../../../docs/sphere_restart.md#curved-elements).
The rule requests no change for `25 m ≤ Δh ≤ 100 m`. Mesh balancing can
still refine an unmarked neighbor.

For longer runs, divide the desired interval by `:Δt` to get a positive
integer `:amr_freq`. With a 30 s step, set `:amr_freq => 120` for hourly
checks. Set `:tend` past the first check and recheck the CFL number on finer meshes.

## Output

Save any previous results before rerunning. The default directory is
`output/ShallowWater/SWsphere/output/`. The shell writes a `TimeValue`
in each snapshot and does not create `simulation.pvd`. In ParaView,
open `sphere_grid_ho` separately for the initial state. For the
[time series](https://docs.paraview.org/en/latest/UsersGuide/dataIngestion.html#handling-temporal-file-series),
select the numbered group starting at `sphere_0001.vtu` for one rank
or `sphere_0001.pvtu` for MPI. Keep the MPI piece directories alongside
the `.pvtu` files.

- **Six-day run.** Color by `vorticity` to see the jet roll up around
  days 4–6. Use `velocity` for glyphs and `w` to check radial drift.
- **AMR test.** Color by the cell field `ad_lvl`. Snapshots precede
  adaptation, so compare `sphere_0002` (60 s) with `sphere_0003` (90 s)
  to see the first refinement.
- **POD.** The default fixed-mesh run computes modes at the end. Set
  `:lpod => false` to skip this step. See [POD files and plots](../../../docs/POD.md#4-what-it-writes).

## References

- [Cubed-sphere geometry and numbering](../../../docs/swsphere.md#cubed-sphere-mesh)
  and [map selection](../../../docs/swsphere.md#cubed-sphere-maps)
- [Galewsky initial condition](../../../docs/swsphere.md#galewsky-initial-condition)
  and [shallow water equations](../../../docs/swsphere.md#shallow-water-equations)
- [Space and time discretization](../../../docs/swsphere.md#space-and-time-discretization)
  and [numerical checks](../../../docs/swsphere.md#numerical-checks)
- [MPI assembly and scaling](../../../docs/swsphere.md#mpi-assembly-and-scaling),
  [VTK fields](../../../docs/swsphere.md#vtk-fields) and [POD modes](../../../docs/swsphere.md#pod-modes)
- [Ten-day SSPRK33 test case](../../../test/CI-runs/ShallowWater/SWsphere/README.md)
