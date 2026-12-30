# Decaying ABC (Beltrami) flow, an exact 3D solution of the Navier-Stokes equations, in
# [-1, 1]³: periodic in x and y, time-dependent Dirichlet data on the z faces.
function user_inputs()
    inputs = Dict(
        :lincompressible      => true,
        :ode_solver           => INS_IMEX(:BDF2),
        :lvisc                => true,
        :visc_model           => AV(),
        :μ                    => [0.0, 0.05, 0.05, 0.05],
        :Δt                   => 0.01,
        :tend                 => 0.5,
        :diagnostics_at_times => (0.0, 0.25, 0.5),
        :interpolation_nodes  => "lgl",
        :nop                  => 7,
        :lread_gmsh           => true,
        :gmsh_filename        => "./meshes/gmsh_grids/hexa_TFI_periodic3D.msh",
        :luse_mesh_cache      => false,
        :outformat            => "vtk",
        :output_dir           => "./output/",
        :loverwrite_output    => true,
    )
    return inputs
end
