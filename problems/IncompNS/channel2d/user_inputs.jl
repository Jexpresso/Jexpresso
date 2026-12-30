# Developed channel flow entering at the left and leaving at the right of [-1, 1]²: a no-slip
# wall, a free-slip symmetry plane, an inflow and a pressure outflow. Started from the
# wrong state (at rest), it must relax to the exact solution in initialize.jl.
function user_inputs()
    inputs = Dict(
        :lincompressible      => true,
        :ode_solver           => INS_IMEX(:BDF2),
        :lvisc                => true,
        :visc_model           => AV(),
        :μ                    => [0.0, 0.5, 0.5],
        :Δt                   => 0.02,
        :tend                 => 20.0,
        :diagnostics_at_times => (0.0, 10.0, 20.0),
        :interpolation_nodes  => "lgl",
        :nop                  => 3,
        :lread_gmsh           => true,
        :gmsh_filename        => "./meshes/gmsh_grids/hexa_TFI_25x25.msh",
        :luse_mesh_cache      => false,
        :outformat            => "vtk",
        :output_dir           => "./output/",
        :loverwrite_output    => true,
    )
    return inputs
end
