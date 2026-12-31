# Incompressible flow

    ∂ρ/∂t  + ∇·(ρu)    = 0
    ∂ρu/∂t + ∇·(ρu⊗u) = −∇p + ∇·(μ∇u) + S,      ∇·u = 0

in 1D, 2D and 3D, on the same path as every other conservation law: `user_flux!`, `rhs!`, the
ODE integrators and the `time_loop!` callbacks. Switch it on with `:lincompressible => true`.
The examples are in `problems/IncompNS/`.

    julia --project=. -e 'using Jexpresso; Jexpresso.run_case("IncompNS", "taylorGreen2d")'

## How it works

`rhs!` assembles advection, viscosity and sources as usual. After the global assembly and before
the boundary constraints, `_build_rhs!` calls `ins_project_rhs!`, which solves a Poisson equation
for the pressure that keeps ∇·u = 0 and adds −∇p to the momentum tendency. The pressure cannot
be found before `user_flux!`, because it depends on the divergence of the fluxes.

| File | Content |
|---|---|
| `projection.jl` | pressure solve inside `rhs!`, output pressure, diagnostics, input checks |
| `integrator.jl` | `INS_IMEX`: implicit viscosity, one pressure solve per step |
| `boundary.jl` | constrained velocity directions and outlets, from `bc_constraints.jl` |
| `multilevel.jl` | preconditioner of the pressure solve |
| `corner_modes.jl` | pressure modes at corners that the velocity cannot see |
| `operators.jl` | matrix-free operators (one set for 1D, 2D, 3D) and conjugate gradients |

## Choosing the integrator

| `:ode_solver` | Pressure solves per step | Viscosity |
|---|---|---|
| any explicit one, e.g. `SSPRK33()` | one per stage | explicit: Δt limited by (node spacing)²/ν |
| `INS_IMEX(:BDF2)` | 1 | implicit |
| `INS_IMEX(:CNAB2)` | 1 | implicit, Crank–Nicolson |

`INS_IMEX(:BDF2)` is the usual choice. `:CNAB2` is slightly more accurate for smooth flows, but it
hardly damps the oscillations of an impulsive start. The advective CFL limits Δt in all of them.

`INS_IMEX` needs `:visc_model => AV()`.

The filter (`:lfilter`) acts on the velocity before the pressure correction in `INS_IMEX`, so it
does not add to ∇·u. With an explicit integrator it acts after the step, and the next pressure
solve removes the divergence it leaves.

## Setting up a case

- **State** (`initialize.jl`): `ρ, ρu(, ρv(, ρw))`.
- **More equations** may follow the momentum, e.g. `ρT` (`heatedCavity2d`). `INS_IMEX` treats their
  diffusion implicitly as ∇·(μ∇(q/ρ)), with the equation's own entry of `:μ`, so `user_primitives!`
  must return q/ρ for them.
- **Fluxes** (`user_flux!`): without the pressure. For constant density set the mass flux to zero.
  For variable density use `ρu`: mass and momentum then share the same fluxes.
- **Viscosity**: `:lvisc => true`, `:visc_model => AV()`, `:μ => [0.0, μ, μ]` (dynamic viscosity),
  and velocities in `user_primitives!`.
- **Sources** (`user_source!`): momentum sources, e.g. `S[3] = -ρ*g`.
- **Boundary conditions** (`user_bc_dirichlet!`): momentum, as in the compressible cases.
  Prescribe it for walls, inflow and moving lids (it may depend on time), or remove its normal part
  for free slip. **A boundary where no momentum is set is an outlet**: the pressure is given there,
  0 or `:incomp_outlet_pressure => Dict("tag" => value)`.
- **Output**: `user_uout!` receives the pressure as the keyword `p`.

Without an outlet p has zero mean, and the prescribed velocities must have no net flux (there is a
warning otherwise).

Other inputs: `:incomp_rtol_p` (1e-8), `:incomp_rtol_u` (1e-10), `:incomp_maxiter` (5000),
`:incomp_precond` (`:multilevel`, or `:jacobi`).

## Limits

- CPU, continuous Galerkin, inexact quadrature, conforming meshes. Laguerre elements, AMR, moisture
  and restart stop the run with a message.
- Viscosity is ∇·(μ∇u) with one constant μ. SGS models have not been tested.
- ∇·u is zero to discretization accuracy, not to round-off.
- The pressure solve takes 8 to 35 iterations whatever the mesh (100 to 8700 elements, density ratios
  up to 1000; the high end is for thin elements). The coarse part, one unknown per element vertex, is
  solved on rank 0: this will limit runs on many ranks, which have not been tried.

## Towards multiphase flow

Only once the limits above are dealt with. Tested already: a density ratio of 10, carried by a uniform flow (the velocity stays uniform to
round-off) and at rest under gravity. Still needed: a phase equation after the momentum (and its
support in `INS_IMEX`), the full stress ∇·(μ(∇u + ∇uᵀ)) with variable μ, surface tension as a
source, and a limiter or filter that keeps ρ positive at sharp interfaces.

## Tests

    julia --project=. test/incompressible/runtests_standalone.jl [group ...]

They also run under `mpiexec`.
