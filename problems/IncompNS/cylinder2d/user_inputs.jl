# Flow past a cylinder in a channel, with the cylinder wall curved exactly (Schäfer & Turek 1996,
# test 2D-2). Re = 100 with the mean inflow velocity 1 and the diameter 0.1: vortices are shed
# with a period of about 0.33. :μ => [0.0, 0.005, 0.005] gives Re = 20, which is steady (2D-1).
# The mesh comes from cylinder.geo.
function user_inputs()
    inputs = Dict(
        :lincompressible      => true,
        :ode_solver           => INS_IMEX(:BDF2),
        :lvisc                => true,
        :visc_model           => AV(),
        :μ                    => [0.0, 0.001, 0.001],
        :Δt                   => 0.00032,
        :tend                 => 8.0,
        :diagnostics_at_times => (0:0.5:8),
        :interpolation_nodes  => "lgl",
        :nop                  => 6,
        :lread_gmsh           => true,
        :gmsh_filename        => "./problems/IncompNS/cylinder2d/cylinder.msh",
        :exact_geometry       => Dict("cylinder" => (:circle, 0.2, 0.2, 0.05)),
        :luse_mesh_cache      => false,
        :outformat            => "vtk",
        :output_dir           => "./output/",
        :loverwrite_output    => true,
    )
    return inputs
end
