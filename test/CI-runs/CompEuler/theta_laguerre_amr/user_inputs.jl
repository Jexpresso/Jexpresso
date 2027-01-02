function user_inputs()
    inputs = Dict(
        #---------------------------------------------------------------------------
        # User define your inputs below: the order doesn't matter
        #---------------------------------------------------------------------------
        :tend                 => 10.0,
        :ode_solver           => CarpenterKennedy2N54(), #ORK256(),#SSPRK33(), #SSPRK33(), #MSRK5(), #SSPRK54(),
        :tinit                => 0.0,
        :Δt                   => 0.2,
        :case                 => "rtb",
        :lsource              => true, 
        :SOL_VARS_TYPE        => PERT(), #TOTAL() is default
        #---------------------------------------------------------------------------
        #Integration and quadrature properties
        #---------------------------------------------------------------------------
        #:lexact_integration  => true,
        #:llump               => true,
        :interpolation_nodes =>"lgl",
        :nop                 => 4,      # Polynomial order
        :nop_laguerre        => 16,
        :xfac_laguerre       => 0.0,
        :yfac_laguerre       => 110.0,
        :llaguerre_bc        => true,
        :laguerre_tag        =>"free_slip",
        #---------------------------------------------------------------------------
        # Physical parameters/constants:
        #---------------------------------------------------------------------------
        :lvisc                => true, #false by default NOTICE: works only for Inexact
        :μ                   => [0.0, 125.0, 125.0, 125.0], #horizontal viscosity constant for momentum
        #---------------------------------------------------------------------------
        # Mesh paramters and files:
        #---------------------------------------------------------------------------
        :lread_gmsh          => true, #If false, a 1D problem will be enforced
        :gmsh_filename       => "./test/CI-runs/CompEuler/theta_laguerre_amr/hexa_TFI_RTB20x20_Lag.msh", #for nop=4
        #---------------------------------------------------------------------------
        # Filter parameters
        #---------------------------------------------------------------------------
        #:lfilter             => true,
        :mu_x                => 0.01,
        :mu_y                => 0.01,
        :filter_type         => "erf",
        #---------------------------------------------------------------------------
        # Plotting parameters
        #---------------------------------------------------------------------------
        :loverwrite_output   => true,
        :outformat           => "vtk",
        :output_dir          => "./output",
        :loutput_pert        => true,  #this is only implemented for VTK for now
        :luse_mesh_cache     => false,
        #---------------------------------------------------------------------------
        # AMR with the Laguerre layer: preadapt half of the top face before
        # t = 0, refine the other half (and the bubble) at the first runtime
        # adaptation; see user_get_preadapt_flags! / user_get_adapt_flags! in
        # initialize.jl.
        #---------------------------------------------------------------------------
        :lpreadapt           => true,
        :preadapt_max_level  => 1,
        :lamr                => true,
        :amr_freq            => 10,
        :amr_max_level       => 1,
        #---------------------------------------------------------------------------
    ) #Dict
    #---------------------------------------------------------------------------
    # END User define your inputs below: the order doesn't matter
    #---------------------------------------------------------------------------

    return inputs
    
end
