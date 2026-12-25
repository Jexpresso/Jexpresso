# Validation and performance

## North Atlantic validation and performance

These results use the `NorthAtlanticReducedGravity20S75N` basin, fourth-order
spectral elements, FP64, SSPRK54, seasonal wind, coastal walls, DynSGS and
the conservative wet/dry limiter. The input mesh contains 26,968 elements.
All runs used Julia 1.11.5, one Julia thread and one BLAS thread per MPI
rank. GPU runs used one RTX 3090 per rank, JACC 1.5.1, CUDA.jl 5.8.5 and
MPI.jl 0.20.22 on a dual-socket Xeon Gold 6258R host.

Use the [JACC guide](../../sphere_jacc.md) to reproduce the short runs and
the [restart guide](../../sphere_restart.md) for the checkpoint settings.
The tables describe different workloads. The eight-step accuracy run
includes explicit synchronization for allocation checks.

### Dynamic AMR accuracy

The regression starts at level zero, takes eight 100 s steps and checks
the depth range every two steps. A threshold of 0.001 m and a maximum
level of one trigger three mesh changes. Output at a window boundary
precedes adaptation. For example, the 200 s checkpoint has 26,968
elements and the 300 s output has 28,558.

| Start of window (s) | Elements after adaptation | Hanging nodes | Extra interface nodes exchanged per rank on two GPUs |
|---:|---:|---:|---:|
| 0 | 26,968 | 0 | 0 |
| 200 | 28,558 | 5,439 | 30 |
| 400 | 33,829 | 18,718 | 52 |
| 600 | 35,812 | 23,114 | 41 |

The last column counts the extra exchange for constraints. Regular
shared-node assembly has its own communication buffers.

One, two and four CPU ranks and one and two GPUs produced identical
forest files and Cartesian coordinates at all nine output times.
The table reports maximum absolute differences across times, elements
and local nodes. Velocity and history errors take the maximum over
components. The viscosity diagnostic starts at the first time step.

| Comparison | Depth (m) | Velocity (m/s) | Two history levels | Viscosity (m²/s) |
|---|---:|---:|---:|---:|
| 1 CPU rank vs 1 GPU | 5.12e-13 | 2.54e-15 | 1.25e-14 | 2.91e-9 |
| 1 CPU rank vs 2 GPUs | 5.12e-13 | 2.54e-15 | 1.25e-14 | 2.91e-9 |
| 2 CPU ranks vs 2 GPUs | 5.68e-13 | 2.42e-15 | 1.21e-14 | 5.91e-9 |
| 4 CPU ranks vs 2 GPUs | 6.25e-13 | 2.59e-15 | 1.31e-14 | 5.41e-9 |
| 1 GPU vs 2 GPUs | 0 | 5.42e-20 | 4.34e-19 | 1.33e-15 |

The largest relative change in volume from the initial frame was below
3.01e-13. The shell integrates mass with a compensated local sum before
MPI reduction. Across these five configurations, all 80 comparisons of
the nodal viscosity met the absolute tolerance of 1e-8 m²/s.

### Remeshing and restart

- A controlled marking test refined at 200 s, left the mesh unchanged at
  400 s and requested coarsening at 600 s. The mesh returned to 26,968
  elements and zero hanging nodes. Each device initialized its mesh cache
  three times over four windows. The largest depth difference between one
  CPU rank and two GPUs was below 6.26e-13 m.
- Two GPUs resumed a four-rank CPU checkpoint at 400 s with both DynSGS
  history levels and applied the pending adaptation. Against the continuous
  four-rank CPU run through 800 s, the maximum errors were below 6.26e-13 m
  in depth and 1.33e-15 m/s in velocity. All five matching forests agreed.

The [allocation check](../../sphere_jacc.md) measured 35 RHS calls per GPU rank
after the first step. Across the single- and dual-GPU runs, CUDA.jl reported
zero new device allocations in 105 calls, including 90 on nonconforming
meshes. A separate 1 MiB allocation on each rank checked the counter.
Mesh construction, remeshing, stage limiting, integrator storage and
output are outside this measurement.

### Fixed-grid timing and memory

The timing runs used uniform initial refinement and disabled dynamic AMR.
The p4est backend ordered coarse roots by their Cartesian Morton key. An
older JeGeom checkout can use a different root order, which changes the
number of partition interfaces. Check that the installed forest constructor
supports `tree_order=:morton` before comparing these measurements.

| Level | Elements | Step (s) | 1 GPU (ms/step) | 2 GPUs (ms/step) | Speedup | 1 GPU (MiB) | 2 GPUs (MiB per GPU) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | 107,872 | 250 | 53.50 | 31.32 | 1.71× | 2,762 | 1,546 |
| 2 | 431,488 | 125 | 208.90 | 105.47 | 1.98× | 10,090 | 5,194 |

Single- and dual-GPU configurations ran separately. Each used 30 warm-up
steps and six timed blocks of 20 steps, synchronizing the device at block
boundaries and using the slowest rank. The timings exclude compilation,
grid construction and VTK output. Level 2 on one GPU included 1.535 s of
garbage collection. The memory figures are per-process samples from
`nvidia-smi` at step 150 and include the CUDA context and memory pool.

The timing data apply to fixed grids. Two-level dynamic AMR on the basin,
peak memory during repartitioning and long-term stability require separate
measurements. The nested-interface regression exercises two dependency
levels on a constructed mesh.

### Base grid and dynamic AMR timings

These measurements compare the same basin inputs on the same GPUs with
the North Atlantic implementation at `980163ad0`. The fixed-grid case
used 26,968 elements and a 500 s step. The dynamic case used a 50 s step,
one refinement level and a 0.05 m depth range threshold. Both AMR runs
followed the same mesh sequence, ending at 41,233 elements.

| Workload | GPUs | Before | Shared solver |
|---|---:|---:|---:|
| Fixed grid (ms/step) | 1 | 17.44 | 17.16 |
| Fixed grid (ms/step) | 2 | 9.04 | 9.01 |
| AMR integration (ms/step) | 1 | 23.10 | 22.53 |
| AMR integration (ms/step) | 2 | 12.89 | 12.67 |
| AMR including mesh changes (s) | 1 | 116.28 | 109.60 |
| AMR including mesh changes (s) | 2 | 76.06 | 65.87 |

Fixed-grid timings use the median of 20-step blocks on the slowest
rank. After 30 warm-up steps, the two versions alternated in four rounds,
reversing the order each round. Each turn ran ten blocks. The first
block after each handoff allowed the GPU clocks to settle, leaving
36 blocks per version and GPU count. The two-GPU difference is smaller
than the variation across rounds. At step 830 the conservative state,
depth, Cartesian velocity, vorticity and DynSGS viscosity all matched
the original version exactly at each GPU count.

The AMR runs used ten windows of 25 steps, with the first two windows
excluded from timing. Integration times cover steps 2 through 25 in
each remaining window. Elapsed times include all 200 steps, adaptation,
repartitioning, state transfer and rebuilding device data. Both AMR runs
disabled VTK output. Host-side mesh operations dominate at this
frequency. Their cost varies between runs.

## SWsphere on one and two GPUs

The Galewsky case used the 600-element cubed sphere, fifth-order elements,
FP64, CarpenterKennedy2N54, the modal filter and constant momentum
diffusion. Each MPI rank used one RTX 3090 with one Julia thread and one
BLAS thread. The reference used one CPU rank. The errors below are the
largest absolute differences at any saved time and element node. The
velocity column takes the maximum over eastward, northward and radial
components.

| Run | GPUs | Depth (m) | Velocity (m/s) | Vorticity (1/s) |
|---|---:|---:|---:|---:|
| Six days, fixed mesh | 1 | 2.84e-10 | 3.20e-11 | 1.09e-16 |
| Six days, fixed mesh | 2 | 1.91e-10 | 1.84e-11 | 7.15e-17 |
| Eight hours, dynamic AMR | 1 | 1.78e-10 | 4.83e-12 | 2.45e-17 |
| Eight hours, dynamic AMR | 2 | 1.87e-10 | 4.81e-12 | 2.98e-17 |

The six-day run used the CFL step, 2,420 steps and 49 frames including
the initial state. POD was enabled with PNG output disabled. All three
runs had a final relative mass change of 2.38e-11 and a peak absolute
radial velocity below 3.4e-14 m/s.

The [AMR run](../../../problems/ShallowWater/SWsphere/README.md#adaptive-mesh-refinement)
used a 30 s step, a 100 m refinement threshold and a 25 m coarsening
threshold. Set `:amr_freq => 120`, `:tend => 28800.0` and
`:ndiagnostics_outputs => 16` for hourly checks and half-hourly output.
The first check refined the mesh to 840 elements with 720 hanging nodes.
The next six checks retained the mesh. All 17 saved forests matched the
CPU reference byte for byte. Two GPUs exchanged 133 additional constraint
nodes per rank.

CUDA.jl reported zero device allocations across all 14,424 RHS calls
in the eight-hour single- and dual-GPU tests, including the first five
calls on each rank. The six-day run omitted allocation instrumentation.

## Single-core CPU benchmark

This single-core comparison uses a Fortran atmospheric model as a
reference for the compressible Navier–Stokes equations with gravity.

$${\bf q}=\begin{bmatrix}
\rho \\
\rho u\\
\rho v\\
\rho \theta
\end{bmatrix}\quad {\bf F}1=\begin{bmatrix}
\rho u\\
\rho u^2 + p\\
\rho u v\\
\rho u \theta
\end{bmatrix}\quad {\bf F}2=\begin{bmatrix}
\rho v\\
\rho v u\\
\rho v^2 + p\\
\rho v \theta
\end{bmatrix}\quad {\bf S}=\begin{bmatrix}
0\\
0\\
-\rho g\\
0
\end{bmatrix}\quad \mu\nabla^2{\bf q}=\mu\begin{bmatrix}
0\\
u_{xx} + u_{zz}\\
v_{xx} + v_{zz}\\
\theta_{xx} + \theta_{zz}
\end{bmatrix}.$$

### Speed

Table: Wall clock time of Jexpresso vs a legacy F90/Modern Fortran code for numerical weather prediction. Simulated 100 seconds of a rising-thermal-bubble test. The name of the time integrators may be different for the two codes so that the notation jexpresso/numa is used to indicate both. The wall clock times are to be taken with a $\pm 0.2$ due to a small variability from one simulation to the next one. 

Timing was measured using Julia 1.9.3 on a Macbook Air M1 2020, with macOS Big Sur Version 11.6.

| Time integrator           | max $\Delta t$ (s)        | Effective resolution (m)  | Order	         | ${\color{red}{Jexpresso}}$ (s)   | ${\color{blue}{F90}}$ (s)|
| :-------------------------| :-------------------------| :-------------------------| :-------------------------| :-------------------------| :------------------------|
| SSPRK53        	    | 0.3                       | "                         | "    			| 9.00  		    | 10.53  		       |
| SSPRK33		    | 0.2      		        | $$125\times 125$$         | 4   		        | 9.75			    | 9.2028		       |
| SSPRK54     	     	    | 0.4                       | "                         | "    			| 10.47 		    |       NA 		       |
| DP5 (Dormand-Prince RK54) | 0.6                       | "                         | "   			| 19.80 		    | 	    NA 		       |
| SSPRK73                   | 0.4                       | "                         | "    		 	| 12.95 		    | 	    NA  	       |
| SSPRK104    	            | 0.6                       | "                         | "                         | 12.50 		    | 	    NA		       |
| CarpenterKennedy2N54      | 0.4                       | "                         | "                         | 10.57 		    | 	    NA		       |
| Tsit5                     | 2.0 (adaptive)            | "                         | "   	                | 19.08 		    | 	    NA		       |


### Mass conservation

Table: Mass conservation of the **advective vs flux forms** of the equations and sensitivity to the time integrators of  DifferentialEquations.jl for the RTB at t = 1000 s viscous. Results are for inexact integration.

| Time integrator       | Advection form        | Flux from              |
| :---------------------| :---------------------| :----------------------|
| MSRK5                 | 7.818062181220379e-16 | 3.9090310906101895e-16 |
| SSPRK53               | 7.622610626689869e-15 | 1.9545155453050947e-16 | 
| SSPRK33               | 5.081740417793246e-15 | 1.1727093271830568e-15 | 

