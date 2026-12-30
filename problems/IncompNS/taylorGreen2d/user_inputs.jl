# Taylor-Green vortices decaying in a periodic box, [-π, π]². Exact solution in initialize.jl.
function user_inputs()
    inputs = Dict(
        :lincompressible      => true,
        :ode_solver           => SSPRK33(),
        :lvisc                => true,
        :visc_model           => AV(),
        :μ                    => [0.0, 0.05, 0.05],
        :Δt                   => 0.01,
        :tend                 => 1.0,
        :diagnostics_at_times => (0.0, 0.5, 1.0),
        :interpolation_nodes  => "lgl",
        :nop                  => 8,
        :lread_gmsh           => true,
        :gmsh_filename        => "./meshes/gmsh_grids/hexa_TFI_2d_2pi.msh",
        :luse_mesh_cache      => false,
        :outformat            => "vtk",
        :output_dir           => "./output/",
        :loverwrite_output    => true,
    )
    return inputs
end
