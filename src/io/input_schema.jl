#---------------------------------------------------------------------------------
# src/io/input_schema.jl — a description of the commonest user_inputs.jl keys.
#
# Data only: nothing here changes a run. mod_inputs.jl remains the place where
# defaults are applied; test/test_input_schema.jl checks that the two agree, that
# every key listed is still read by the code, and that the decks in problems/ use
# values the schema allows. To describe one more input, add one more `spec` line.
#
# Free of Jexpresso types, like input_overrides.jl, so that tools and tests can
# include it in a bare Julia. Inputs whose value is a Julia object (`SSPRK54()`)
# are therefore given as the text a deck would contain.
#
# UNITS are those of the atmospheric cases (SI). A non-dimensional case, such as
# CompEuler/sod1d, uses its own scales.
#---------------------------------------------------------------------------------

"""
    Derived(text)

Marks a default that is not a constant, `text` saying where it comes from.
"""
struct Derived
    text::String
end

"""
    InputSpec

Description of one key of `user_inputs.jl`.

* `key`: the name, without the colon.
* `group`: one of `INPUT_GROUPS`.
* `kind`: one of `INPUT_KINDS`.
* `default`: the value used when the deck leaves the key out, `nothing` if there is
  none, or a [`Derived`](@ref).
* `level`: `:basic` for what a new user needs first, otherwise `:expert`.
* `units`: SI units, or `""`.
* `choices`: the values accepted, empty if they cannot be listed. For the kind
  `:julia` they are Julia source text.
* `needs`: `key => value` of the input that makes this one matter, or `nothing`.
* `help`: one or two sentences for someone new to Jexpresso.
"""
struct InputSpec
    key::Symbol
    group::Symbol
    kind::Symbol
    default::Any
    level::Symbol
    units::String
    choices::Vector{String}
    needs::Union{Nothing,Pair{Symbol,Any}}
    help::String
end

"""
What a value may be: `:list` is a list of numbers, `:number_or_list` either form,
`:choice` a string out of `choices`, `:julia` a Julia object.
"""
const INPUT_KINDS = (:bool, :integer, :number, :string, :path, :list, :number_or_list, :choice, :julia)

"Groups of inputs and their titles, in display order."
const INPUT_GROUPS = [
    :time           => "Time integration",
    :mesh           => "Mesh",
    :discretization => "Discretization and equations",
    :viscosity      => "Viscosity and turbulence",
    :filter         => "Filter",
    :physics        => "Physics and boundary fluxes",
    :output         => "Output",
    :restart        => "Restart",
    :terrain        => "Terrain and vertical stretching",
    :refinement     => "Mesh refinement",
]

function _build_input_schema()
    schema = InputSpec[]
    group  = :time
    spec(key, kind, default, help; level = :expert, units = "", choices = String[], needs = nothing) =
        push!(schema, InputSpec(key, group, kind, default, level, units, choices, needs, help))

    #--- Time integration ---
    spec(:tend, :number, 0.0, "Time at which the simulation stops."; level = :basic, units = "s")
    spec(:Δt, :number, 0.1, "Time step. If the run blows up in its first steps, try a smaller one; refining the mesh or raising :nop also calls for a smaller step."; level = :basic, units = "s")
    spec(:tinit, :number, 0.0, "Time at which the simulation starts."; units = "s")
    spec(:ode_solver, :julia, "SSPRK54()", "Time integration scheme. The choices are common explicit schemes; other OrdinaryDiffEq.jl solvers can be used. Linear problems (:llinsolve) take the name of a linear solver instead."; level = :basic,
         choices = ["SSPRK33()", "SSPRK53()", "SSPRK54()", "CarpenterKennedy2N54()"])
    spec(:ode_adaptive_solver, :bool, false, "Let the scheme adjust the time step to its error estimate. Needs a scheme that provides one.")
    spec(:llinsolve, :bool, false, "Solve one linear system instead of advancing in time, for steady problems such as Elliptic and Helmholtz.")

    #--- Mesh ---
    group = :mesh
    spec(:lread_gmsh, :bool, nothing, "Read the mesh from a gmsh file. When false, Jexpresso builds a uniform 1D mesh from :nelx, :xmin and :xmax."; level = :basic)
    spec(:gmsh_filename, :path, nothing, "Mesh file (.msh), relative to the Jexpresso folder. Its boundary names must be the ones the case's user_bc.jl expects."; level = :basic, needs = :lread_gmsh => true)
    spec(:nelx, :integer, nothing, "Number of elements of the 1D mesh. More elements give a finer solution, and call for a smaller time step."; level = :basic, needs = :lread_gmsh => false)
    spec(:xmin, :number, nothing, "Left end of the 1D domain."; level = :basic, units = "m", needs = :lread_gmsh => false)
    spec(:xmax, :number, nothing, "Right end of the 1D domain."; level = :basic, units = "m", needs = :lread_gmsh => false)
    spec(:lperiodic_1d, :bool, false, "Make the 1D domain periodic: what leaves at one end enters at the other."; needs = :lread_gmsh => false)
    spec(:xscale, :number, 1.0, "Rescale the mesh in x by half this value, so that a mesh spanning [-1, 1] becomes :xscale wide. Exactly 1.0 means no scaling.")
    spec(:yscale, :number, 1.0, "As :xscale, in y.")
    spec(:xdisp, :number, 0.0, "Shift added to the x coordinates of the mesh, before :xscale is applied.")
    spec(:ydisp, :number, 0.0, "As :xdisp, in y.")
    spec(:luse_mesh_cache, :bool, true, "Store the processed mesh in the case folder and reuse it in later runs. The files can be large.")
    spec(:lgrid_only, :bool, false, "Build the mesh, write it out and stop, to check it before a simulation.")

    #--- Discretization and equations ---
    group = :discretization
    spec(:nop, :integer, 4, "Polynomial order of the elements. Each element has nop + 1 points per direction; a higher order is more accurate where the solution is smooth, and costs more."; level = :basic)
    spec(:interpolation_nodes, :choice, "lgl", "Points inside each element: Legendre-Gauss-Lobatto (lgl), Legendre-Gauss (lg), Chebyshev-Gauss (cg) or Chebyshev-Gauss-Lobatto (cgl). Every case in the repository uses lgl.";
         choices = ["lgl", "lg", "cg", "cgl"])
    spec(:lexact_integration, :bool, false, "Integrate with extra quadrature points instead of the interpolation points. The mass matrix is then no longer diagonal.")
    spec(:SOL_VARS_TYPE, :julia, "TOTAL()", "Whether the unknowns are the full fields, TOTAL(), or their departure from a reference state, PERT(). The case's files must support the choice.";
         choices = ["TOTAL()", "PERT()"])
    spec(:energy_equation, :choice, "theta", "Form of the energy equation: potential temperature (theta), total energy (energy) or moist static energy (static_energy). The case's files are written for one of them.";
         choices = ["theta", "energy", "static_energy"])
    spec(:flux_differencing, :bool, false, "Compute the volume terms with two-point fluxes, which is more robust for under-resolved flow.")
    spec(:volume_flux, :julia, Derived("ranocha() with :flux_differencing, otherwise none"), "Two-point flux used by :flux_differencing. The artiano_* fluxes are 2D only.";
         needs = :flux_differencing => true,
         choices = ["ranocha()", "kennedy_gruber()", "shima_et_al()", "chandrashekar()", "artiano_ec()", "artiano_tec()", "artiano_etec()", "central_euler()", "central_theta()"])

    #--- Viscosity and turbulence ---
    group = :viscosity
    spec(:lvisc, :bool, false, "Add viscosity or a turbulence model. Steep fronts and under-resolved flow usually need it to stay stable."; level = :basic)
    spec(:visc_model, :julia, "AV()", "Viscosity model: constant coefficient AV(), Smagorinsky SMAG(), Vreman VREM(), or residual-based dynamic DSGS(), with variants for magnetohydrodynamics and shallow water."; level = :basic,
         needs = :lvisc => true, choices = ["AV()", "SMAG()", "VREM()", "DSGS()", "DSGS_MHD()", "DSGS_SW()"])
    spec(:μ, :number_or_list, 0.0, "One value per equation, or a single value for all. With AV() it is the viscosity itself; with the other models it multiplies what the model computes, so 1.0 keeps the model as it is and 0.0 turns it off for that equation."; level = :basic, needs = :lvisc => true)
    spec(:C_s, :number, Derived("0.21, the constant in PhysicalConst"), "Smagorinsky constant. Atmospheric boundary layer runs normally use 0.13 to 0.18."; needs = :visc_model => "SMAG()")
    spec(:lrichardson, :bool, false, "Reduce turbulent mixing where the air is stably stratified. Recommended for stratified atmospheres."; needs = :lvisc => true)
    spec(:lwall_damping, :bool, false, "Limit the Smagorinsky mixing length close to the ground."; needs = :visc_model => "SMAG()")
    spec(:Pr, :number, 0.1, "Artificial Prandtl number: how strongly DSGS() diffuses heat compared with momentum. Used in 2D and in dry 3D cases; the other models ignore it."; needs = :visc_model => "DSGS()")
    spec(:dsgs_CR, :number, 1.0, "Coefficient of the residual-based viscosity in the dynamic models; typically 0.1 to 1."; needs = :lvisc => true)
    spec(:dsgs_Cmax, :number, 0.5, "Cap on the viscosity of the dynamic models, relative to the point spacing times the fastest wave speed; typically 0.15 to 0.5."; needs = :lvisc => true)

    #--- Filter ---
    group = :filter
    spec(:lfilter, :bool, false, "Damp the smallest scales inside each element, which helps to control numerical noise.")
    spec(:filter_type, :choice, "erf", "Shape of the filter across polynomial modes."; needs = :lfilter => true, choices = ["erf", "quad", "exp"])
    spec(:mu_x, :number, 0.0, "Filter strength along the first element direction, from 0 (none) to 1 (full). Decks use 0.01 to 0.5."; needs = :lfilter => true)
    spec(:mu_y, :number, 0.0, "Filter strength along the second element direction, as :mu_x."; needs = :lfilter => true)
    spec(:mu_z, :number, 0.0, "Filter strength along the third element direction, as :mu_x."; needs = :lfilter => true)

    #--- Physics and boundary fluxes ---
    group = :physics
    spec(:lsource, :bool, false, "Include the source terms of the case's user_source.jl, such as gravity."; level = :basic)
    spec(:lmoist, :bool, false, "Include moisture and cloud microphysics. Only for cases written with moist equations.")
    spec(:lprecip, :bool, false, "Let precipitation form and fall."; needs = :lmoist => true)
    spec(:lsponge, :bool, false, "Absorb waves near the top of the domain. Only works in cases whose user_source.jl reads it.")
    spec(:zsponge, :number, 14000.0, "Height at which the absorbing layer starts."; units = "m", needs = :lsponge => true)
    spec(:bdy_fluxes, :bool, false, "Add surface fluxes at the boundaries: those of the case's user_bc_neumann!, or the wall model on boundaries named MOST in the mesh.")
    spec(:sounding_file, :path, "empty", "Atmospheric profile read by the case's initialize.jl, if it uses one.")

    #--- Output ---
    group = :output
    spec(:outformat, :choice, Derived("no output"), "Format of the results: pictures (png), ParaView files (vtk), or data files (hdf5, netcdf)."; level = :basic,
         choices = ["png", "vtk", "hdf5", "netcdf"])
    spec(:diagnostics_at_times, :number_or_list, Derived("the value of :tend"), "Times at which results are written, for example (0:10:100)."; level = :basic, units = "s")
    spec(:output_dir, :path, "none", "Folder for the results, which go in <equations>/<case> below it. With \"none\" they are written in the case folder."; level = :basic)
    spec(:loverwrite_output, :bool, false, "Write into the same folder at every run, replacing earlier results. When false, each run gets a folder named after its date and time.")
    spec(:lwrite_initial, :bool, true, "Also write the initial condition.")
    spec(:plot_matrix, :bool, true, "Draw all variables in one picture instead of one picture each."; needs = :outformat => "png")
    spec(:lstep_heartbeat, :bool, false, "Print progress during the run: step, time, speed and estimated time left.")
    spec(:lstatus_file, :bool, false, "Write the progress of the run to status.jsonl in the output folder, for a GUI or a script to read.")
    spec(:lcrash_guard, :bool, false, "Check the solution for invalid values and, if it blows up, save the last good state and a report before stopping.")

    #--- Restart ---
    group = :restart
    spec(:restart_time, :number_or_list, 0.0, "How often to save a restart file, or the list of times at which to save one; 0 means never. Ignored with :lamr."; units = "s")
    spec(:lrestart, :bool, false, "Continue from a restart file instead of the initial condition. Ignored with :lamr.")
    spec(:restart_input_file_path, :path, Derived("the restart folder of this run's output"), "Folder that holds the restart files to continue from."; needs = :lrestart => true)

    #--- Terrain and vertical stretching ---
    group = :terrain
    spec(:lwarp, :bool, false, "Deform the mesh to follow a mountain at the ground.")
    spec(:mount_type, :choice, nothing, "Shape of the mountain: a smooth bell (agnesi), a bell with ripples (schar, which also needs :lambda_mount), a cosine of period :a_mount (sauer) or as long as the domain (LESICP), or elevation data (real topography). 2D meshes only have agnesi and schar.";
         needs = :lwarp => true, choices = ["agnesi", "schar", "sauer", "LESICP", "real topography"])
    spec(:h_mount, :number, 1.0, "Height of the mountain."; units = "m", needs = :lwarp => true)
    spec(:a_mount, :number, 10000.0, "Half-width of the mountain; for sauer, the distance between crests."; units = "m", needs = :lwarp => true)
    spec(:c_mount, :number, 0.0, "Position of the centre of an agnesi mountain along x."; units = "m", needs = :mount_type => "agnesi")
    spec(:lstretch, :bool, false, "Concentrate mesh points near the ground.")
    spec(:stretch_type, :choice, "powerlaw", "How points are distributed with height in 3D: a power law, or set by the size of the first cell, optionally with a second block above. 2D meshes always use the power law.";
         needs = :lstretch => true, choices = ["powerlaw", "fixed_first", "fixed_first_twoblocks_weak", "fixed_first_twoblocks_strong", "two_block uniformish"])
    spec(:stretch_factor, :number, nothing, "Exponent of the power law: 1 leaves the mesh uniform and larger values bring points closer to the ground. Must be given whenever :lstretch is on."; needs = :lstretch => true)
    spec(:first_zelement_size, :number, 1.0, "Target spacing next to the ground, for the types other than powerlaw."; units = "m", needs = :lstretch => true)
    spec(:zlevel_transition, :number, 1.0e9, "Height at which the lower block ends, for the two-block types."; units = "m", needs = :lstretch => true)

    #--- Mesh refinement ---
    group = :refinement
    spec(:linitial_refine, :bool, false, "Refine the whole mesh once, before the run starts.")
    spec(:init_refine_lvl, :integer, 0, "How many times to halve the elements at the start. Each level multiplies their number by 4 in 2D and by 8 in 3D."; needs = :linitial_refine => true)
    spec(:lamr, :bool, false, "Refine and coarsen the mesh during the run, where the case's refinement criterion asks for it.")
    spec(:amr_freq, :integer, 0, "Number of time steps between two mesh adaptations. Must be at least 1 with :lamr."; needs = :lamr => true)
    spec(:amr_max_level, :integer, 0, "Largest number of times an element may be refined during the run."; needs = :lamr => true)
    spec(:lpreadapt, :bool, false, "Refine the mesh where the case asks for it before the run starts.")
    spec(:preadapt_max_level, :integer, 0, "Largest number of times an element may be refined by :lpreadapt."; needs = :lpreadapt => true)

    return schema
end

"Descriptions of the commonest inputs, grouped in the order of `INPUT_GROUPS`."
const INPUT_SCHEMA = _build_input_schema()

"The [`InputSpec`](@ref) of `key`, or `nothing` if the schema does not list it."
function input_spec(key::Symbol)
    i = findfirst(s -> s.key === key, INPUT_SCHEMA)
    return i === nothing ? nothing : INPUT_SCHEMA[i]
end
