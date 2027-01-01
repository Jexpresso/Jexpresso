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
| `INS_IMEX(:CNAB3)` | 1 | implicit, Crank–Nicolson |

`INS_IMEX(:BDF2)` is the usual choice. `:CNAB3` is slightly more accurate for smooth flows, but it
hardly damps the oscillations of an impulsive start. The advective CFL limits Δt in all of them: keep
the CFL number printed at each output below about 0.4 with `INS_IMEX`. Above the limit a run can look
fine for many steps and then blow up within a few: a 3D Taylor-Green run at order 7 did so at 0.64.

`INS_IMEX` needs `:visc_model => AV()`.

## Advection

`user_flux!` gives the conservative fluxes ρu⊗u. `rhs!` then adds the term that makes the advection
skew-symmetric, so that it creates no kinetic energy even where ∇·u is not exactly zero. Without it
(`:incomp_advection => :conservative`) a shear layer at Re = 1e4 blows up. The correction assumes that
every equation is advected by the momentum in the state, as in ∇·(ρu φ).

## Filter

No filter is needed for stability, but it improves under-resolved flows. Give its strength as a rate:

    :incomp_filter_rate => σ        # 1/time; sets :lfilter and μ = 1 - exp(-σΔt)

The error depends on σ and not on Δt, whereas the same `:mu_x` is stronger at a smaller step. About
**σ = U/h** (U velocity, h element size) is a good value. L2 errors against a fine mesh:

| σh/U | shear layer, order 5 | shear layer, order 7 | σh/U | no-slip cavity, Re = 1000, order 5 |
|---|---|---|---|---|
| 0 | 0.219 | 0.075 | 0 | 8.9e-4 |
| 0.1 | 0.194 | 0.065 | 0.05 | 8.9e-4 |
| 0.4 | 0.132 | 0.047 | 0.2 | 9.2e-4 |
| 1.2 | 0.074 | 0.033 | 0.6 | 1.03e-3 |
| 4 (6.6 at order 7) | 0.065 | 0.028 | 2 | 1.43e-3 |

Beyond σh/U = 1 the shear layer gains little and the wall-bounded flow loses.

In 3D turbulence a stronger filter pays: start at **σ = 2U/h**. Taylor-Green vortex at Re = 1600, 8³
elements in the periodic box; error of the velocity at 125 points against 32³ elements of order 7
(symmetric octant), and kinetic energy at t = 9 (reference 0.0862):

| σh/U | error t = 5 | t = 8 | t = 10 | energy |
|---|---|---|---|---|
| order 5: 0 | 0.54 | 1.11 | 1.93 | 0.0722 |
| 0.5 | 0.34 | 0.63 | 0.70 | 0.0715 |
| 1 | 0.22 | 0.47 | 0.53 | 0.0742 |
| 2 | 0.13 | 0.36 | 0.50 | 0.0772 |
| 4 | 0.14 | 0.39 | 0.49 | 0.0787 |
| 16 | 0.18 | 0.50 | 0.73 | 0.0761 |
| order 7: 0 | 0.33 | 0.69 | 0.86 | 0.0747 |
| 1 | 0.10 | 0.26 | 0.42 | 0.0808 |

The reference itself changes by 0.02, 0.05 and 0.10 between orders 5 and 7. The filter is no turbulence
model: all these runs lose too much energy.

Leave the filter off when
the flow is resolved. It is Jexpresso's Boyd-Vandeven filter on Legendre modes, which moves the values
at the ends of the elements, the walls included; `INS_IMEX` applies it before the pressure
correction and restores the wall values. With an explicit integrator it acts after the step, and the
next pressure solve removes the divergence it leaves.

## Curved elements

In 2D, `:exact_geometry => Dict("tag" => (:circle, xc, yc, r))` puts the nodes of a wall on a circle
(`cylinder2d`). Flow past a cylinder in a channel (Schäfer & Turek 1996):

| | drag | lift | Strouhal |
|---|---|---|---|
| Re = 20, published | 5.5795 | 0.0106 | |
| 120 elements, order 5 | 5.563 | 0.0083 | |
| same, straight-sided cylinder | 5.504 | 0.0071 | |
| Re = 100, published (maxima) | 3.22-3.24 | 0.98-1.02 | 0.295-0.305 |
| same 120 elements, order 6 | 3.237 | 0.983 | 0.302 |

On curved elements the advection conserves energy to discretization accuracy, not to round-off (rate
6e-5 at order 4 and 2e-8 at order 7 on a warped 3D mesh, where the plain fluxes give 14). An exactly
conservative form was tried: it is less accurate at low order and no more stable, so it is not used.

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
`:incomp_precond` (`:multilevel`, or `:jacobi`), `:incomp_advection` (`:skew`, or `:conservative`).

## Limits

- CPU, continuous Galerkin, inexact quadrature, conforming meshes. Laguerre elements, AMR, moisture
  and restart stop the run with a message.
- Viscosity is ∇·(μ∇u) with a constant μ (extra equations have their own). SGS models have not been
  tested.
- ∇·u is zero to discretization accuracy, not to round-off.
- The pressure solve takes 8 to 35 iterations whatever the mesh (100 to 8700 elements, density ratios
  up to 1000; the high end is for thin elements). The coarse part, one unknown per element vertex, is
  solved on rank 0: this will limit runs on many ranks. 1, 4 and 16 ranks give the same energy to 13
  digits; more have not been tried.

## Towards multiphase flow

Only once the limits above are dealt with. Tested already: a density ratio of 10, carried by a
uniform flow (the velocity stays uniform to round-off) and at rest under gravity. Still needed: a
phase equation after the momentum, the full stress ∇·(μ(∇u + ∇uᵀ)) with variable μ, surface tension as a
source, and a limiter or filter that keeps ρ positive at sharp interfaces.

## Tests

    julia --project=. test/incompressible/runtests_standalone.jl [group ...]

They also run under `mpiexec`.
