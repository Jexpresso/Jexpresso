function user_inputs()
    inputs = Dict(
        #---------------------------------------------------------------------------
        # Helmholtz -∇²u + rconst u = S with the Laguerre layer on an oblique
        # (30°) face whose edges are graded (1.3) along it. Same exact solution
        # as Helmholtz/case1_laguerre, rotated; see exact.jl.
        #---------------------------------------------------------------------------
        :tend                 => 1000.0,
        :ode_solver           => "BICGSTABLE",
        :ndiagnostics_outputs => 1,
        :lsource              => true,
        :llinsolve            => true,
        :ldss_laplace         => true,
        :ldss_differentiation => false,
        :rconst               => (10.0),
        #---------------------------------------------------------------------------
        :interpolation_nodes => "lgl",
        :nop                 => 6,
        :nop_laguerre        => 20,
        :xfac_laguerre       => 1.0,   # f_x = f_y: columns normal to the face
        :yfac_laguerre       => 1.0,
        #---------------------------------------------------------------------------
        # 3x4 quads of the rectangle s ∈ [0,5], t ∈ [-π/2, π/2] rotated by 30°,
        # built in physical coordinates (no scaling).
        :lread_gmsh          => true,
        :gmsh_filename       => "./test/CI-runs/Helmholtz/case1_laguerre_oblique/quad_oblique30_laguerre.msh",
        #---------------------------------------------------------------------------
        :outformat           => "hdf5",
        :output_dir          => "./output/",
        :loverwrite_output   => true,
    ) #Dict
    return inputs
end
