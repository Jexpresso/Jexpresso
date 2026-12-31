# Natural convection in a square with a hot left wall and a cold right wall, Boussinesq
# approximation, Ra = 1e4 and Pr = 0.71. Lengths in units of the side, temperature between 0
# and 1, velocity in units of sqrt(g β ΔT L). Steady state to compare with de Vahl Davis,
# Int. J. Numer. Meth. Fluids 3 (1983): Nusselt number 2.243.
# The temperature is an equation after the momentum.
function user_inputs()
    Ra, Pr = 1.0e4, 0.71
    ν, κ   = sqrt(Pr/Ra), 1/sqrt(Ra*Pr)
    inputs = Dict(
        :lincompressible      => true,
        :ode_solver           => INS_IMEX(:BDF2),
        :lvisc                => true,
        :visc_model           => AV(),
        :μ                    => [0.0, ν, ν, κ],
        :lsource              => true,
        :Δt                   => 0.05,
        :tend                 => 100.0,
        :diagnostics_at_times => (0.0, 20.0, 50.0, 100.0),
        :interpolation_nodes  => "lgl",
        :nop                  => 4,
        :lread_gmsh           => true,
        :gmsh_filename        => "./meshes/gmsh_grids/hexa_TFI_10x10_LID.msh",
        :luse_mesh_cache      => false,
        :outformat            => "vtk",
        :output_dir           => "./output/",
        :loverwrite_output    => true,
    )
    return inputs
end
