# Lid-driven cavity at Re = 100 on [0, 1]², started from rest. Steady state to compare with
# Ghia, Ghia & Shin, J. Comput. Phys. 48 (1982).
function user_inputs()
    inputs = Dict(
        :lincompressible      => true,
        :ode_solver           => INS_IMEX(:BDF2),
        :lvisc                => true,
        :visc_model           => AV(),
        :μ                    => [0.0, 0.01, 0.01],   # Re = 100
        :Δt                   => 0.005,
        :tend                 => 20.0,
        :diagnostics_at_times => (0.0, 5.0, 10.0, 15.0, 20.0),
        :interpolation_nodes  => "lgl",
        :nop                  => 5,
        :lread_gmsh           => true,
        :gmsh_filename        => "./meshes/gmsh_grids/hexa_TFI_10x10_LID.msh",
        :luse_mesh_cache      => false,
        :outformat            => "vtk",
        :output_dir           => "./output/",
        :loverwrite_output    => true,
    )
    return inputs
end
