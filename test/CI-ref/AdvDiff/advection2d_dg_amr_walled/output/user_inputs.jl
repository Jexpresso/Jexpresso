function user_inputs()
    inputs = Dict(
        #---------------------------------------------------------------------------
        # User define your inputs below: the order doesn't matter
        #---------------------------------------------------------------------------
        :tinit                => 0.0,
        :tend                 => 4.0,
        :ode_solver           => SSPRK33(), #ORK256(),#SSPRK33(), #SSPRK33(), #MSRK5(), #SSPRK54(),
        :Δt                   => 0.025,
        :ndiagnostics_outputs => 10,
        :diagnostics_at_times => collect(0.0:0.5:4.0),  # a frame every 0.5, which is the time between two adapts (:amr_freq * :Δt)
        :lsource              => false,
        #:backend              => MetalBackend(),
        #:CL                   => NCL(), #CL() is defaults
        #:SOL_VARS_TYPE        => PERT(), #TOTAL() is default
        #---------------------------------------------------------------------------
        #Integration and quadrature properties
        #---------------------------------------------------------------------------
        :interpolation_nodes =>"lgl",
        :nop                 => 4,      # Polynomial order
        :lexact_integration  => false,  # collocated LGL — required for the entrywise operator verification
        :AD                  => DiscGal(),
        :numerical_flux      => upwind_flux(),
        #---------------------------------------------------------------------------
        # Physical parameters/constants:
        #---------------------------------------------------------------------------
        :lvisc                => false, # inviscid; the viscous path is flag-gated (rhs.jl), not μ-gated -- viscous DG is not implemented
        # NOTE: :flux_differencing must stay unset/false under DiscGal — the flux-differencing volume path
        # (_expansion_inviscid_flux_differencing!) dispatches on AD and has no DiscGal method.
        :ivisc_equations      => [1],
        :μ                    => [0.0], #kinematic viscosity constant for θ equation
        #---------------------------------------------------------------------------
        # Mesh paramters and files:
        #---------------------------------------------------------------------------
        :lread_gmsh          => true, #If false, a 1D problem will be enforced
        :gmsh_filename       => "./test/CI-runs/AdvDiff/advection2d_dg_amr_walled/gate2d_4x4_walled.msh", #for nop=4
        #---------------------------------------------------------------------------
        # Mesh adaptation, one level deep, on a 4x4 mesh of [-5, 5] x [0, 20]
        # whose four sides are tagged "wall". user_bc.jl sets q = 0 there. The
        # preadapt refines the two elements the pulse starts in (initialize.jl).
        # After that user_get_adapt_flags! flags elements from the solution
        # every :amr_freq steps, which is every 0.5 time units. The velocity is
        # (0.5, 1), so by t = 4 the pulse center has moved from (0, 8) to
        # (2, 12) and is still 3 length units from the nearest wall. The run
        # covers wall faces on refined elements and does not cover the pulse
        # leaving through a wall.
        #---------------------------------------------------------------------------
        :lpreadapt           => true,
        :preadapt_max_level  => 1,
        :lamr                => true,
        :amr_freq            => 20,
        :amr_max_level       => 1,
        :amr_start_time      => 0.0,
        #---------------------------------------------------------------------------
        # Plotting parameters
        #---------------------------------------------------------------------------
        :outformat           => "vtk",
        :output_dir          => "./output/",
        :loutput_pert        => true,  #this is only implemented for VTK for now
        #---------------------------------------------------------------------------
    ) #Dict
    #---------------------------------------------------------------------------
    # END User define your inputs below: the order doesn't matter
    #---------------------------------------------------------------------------

    return inputs
    
end
