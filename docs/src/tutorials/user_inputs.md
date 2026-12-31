# `user_inputs.jl`
Every user-defined problem has its own namelist/input file called `user_inputs.jl`.
A sample user_inputs.jl file with all possible entries (notice that not all entries are necessary).
Use `#` to comment a line. When a line is commented or not explicitaly give, default values will be used. 
The entries (with default values) are defined in `src/io/mod_inputs.jl`.


```
function user_inputs()
    
    inputs = Dict(
        #---------------------------------------------------------------------------
        # User define your inputs below: the order doesn't matter
        #---------------------------------------------------------------------------
        :ode_solver           => SSPRK54(), #From the suite of solvers of 
        :Δt                   => 0.4,
        :tinit                => 0.0,
        :tend                 => 1000.0,
        #:tinit                => 100.0,
        #:tend                 => 1000.0,
        #:lrestart             => true,
        :restart_input_file_path => "./output/CompEuler/theta/",
        :diagnostics_at_times => (0:100:1000),
        :lsource              => true, 
        #:backend              => MetalBackend(),
        #:SOL_VARS_TYPE        => PERT(), #TOTAL() is default
        #---------------------------------------------------------------------------
        #Integration and quadrature properties
        #---------------------------------------------------------------------------
        :interpolation_nodes =>"lgl",
        :nop                 => 4,      # Polynomial order
        #---------------------------------------------------------------------------
        # Physical parameters/constants:
        #---------------------------------------------------------------------------
        :lvisc                => true,                   #false by default
        :ivisc_equations      => [1, 2, 3, 4],           # use [], not ()!
        :μ                   => [0.0, 20.0, 20.0, 60.0], # use [], not ()!
        #---------------------------------------------------------------------------
        # Filter parameters
        # The modal filter is applied to the solution once per completed time
        # step (not at every Runge-Kutta stage); mu_x/mu_y/mu_z set its strength.
        #---------------------------------------------------------------------------
        #:lfilter             => true,
        #:mu_x                => 0.01,
        #:mu_y                => 0.01,
        #:filter_type         => "erf",
        #:filter_basis        => "legendre",  # default; "hierarchical" keeps element-end
        #                                     # values but can add energy (not recommended)
	#---------------------------------------------------------------------------
        # Mesh paramters and files:
        #---------------------------------------------------------------------------
        :lread_gmsh          => true, #If false, a 1D problem will be enforced
        :gmsh_filename       => "./meshes/gmsh_grids/hexa_TFI_RTB20x20.msh",
	#---------------------------------------------------------------------------
	# init_refinement
	#---------------------------------------------------------------------------
	# When true this takes the input mesh (which can be as coarse as you'd like)
	# and statically refine it as many times as the value of :init_refine_lvl
	# E.g. Given a grid of 20x10x3 elements, 
	#  :init_refine_lvl => 1 will generate a 40x20x6 grid (octree)
	#---------------------------------------------------------------------------
	:linitial_refine     => false,
	:init_refine_lvl     => 1,
	#---------------------------------------------------------------------------
        # AMR: Adaptive Mesh Refinement (different from initial_refinement)
        #---------------------------------------------------------------------------
        :ladapt              => false,
        :amr_freq            => 200, #AMR is triggered every :amr_freq steps
        :amr_max_level       => 2,   #levels of oct/quadtree subdivisions
	#---------------------------------------------------------------------------
        # Plotting parameters
        #---------------------------------------------------------------------------
        :outformat           => "vtk",
        :loverwrite_output   => true,
        :lwrite_initial      => false,
        :output_dir          => "./output",
        #:output_dir          => "./test/CI-run",
        :loutput_pert        => true,  #this is only implemented for VTK for now
        #---------------------------------------------------------------------------
    ) #Dict
    #---------------------------------------------------------------------------
    # END User define your inputs below: the order doesn't matter
    #---------------------------------------------------------------------------

    return inputs
    
end
```

## Misspelled inputs

At the start of a run, Jexpresso lists the inputs that have no effect because nothing reads them, with the closest existing name if there is one:

```
 # WARNING: these inputs have no effect, because nothing in Jexpresso or in this case reads them:
 #   :outfromat   (did you mean :outformat?)
```

The run continues. An input that only your case uses is recognized as soon as one of the case's own files, such as `initialize.jl`, mentions it. An input read by the code in `src` must be listed in `src/io/input_schema.jl` or `src/io/input_checks.jl`.

## Changing inputs without editing the deck

A TOML file can replace values of `user_inputs.jl` for a single run. For example, `my_run.toml`:

```toml
tend = 0.1
nelx = 200
"Δt" = 5.0e-5
"μ"  = [0.5, 0.5, 0.5]
```

```julia
Jexpresso.run_case("CompEuler", "sod1d"; overrides = "my_run.toml")
```

or, in script form, `julia --project=. src/Jexpresso.jl CompEuler sod1d --overrides my_run.toml`.

* Keys are those of `user_inputs.jl`, without the colon. TOML requires quotes around non-ASCII keys such as `"Δt"`.
* Numbers, strings, `true`/`false` and lists can be set, and a value must be of the same kind as the deck's. Inputs that are Julia objects, such as `:ode_solver` or `:visc_model`, can only be changed in the deck.
* Overrides are applied before Jexpresso fills in its defaults, but after the deck has run. If a deck computes one input from another, overriding the second does not update the first.
* The log lists every override, and marks those the deck does not set.

Every run writes `resolved_inputs.toml` to its output directory, with the values it used after the deck, the overrides and the defaults were combined. The overrides file is saved next to it as `input_overrides.toml`.
