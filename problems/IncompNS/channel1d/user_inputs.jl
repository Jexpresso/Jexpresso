# 1D incompressible flow: u depends on time only (∂u/∂x = 0), so the pressure carries the
# whole momentum balance. Unsteady inflow at the left, p = 0 at the right, and a body force.
# Exact solution in initialize.jl.
function user_inputs()
    inputs = Dict(
        :lincompressible      => true,
        :ode_solver           => SSPRK33(),
        :lvisc                => true,
        :visc_model           => AV(),
        :μ                    => [0.0, 0.01],
        :Δt                   => 0.005,
        :tend                 => 1.0,
        :diagnostics_at_times => (0.0, 0.5, 1.0),
        :lsource              => true,
        :interpolation_nodes  => "lgl",
        :nop                  => 6,
        :lread_gmsh           => false,
        :luse_mesh_cache      => false,
        :xmin                 => 0.0,
        :xmax                 => 1.0,
        :nelx                 => 8,
        :outformat            => "png",
        :output_dir           => "./output/",
        :loverwrite_output    => true,
    )
    return inputs
end
