# Run each test in a fresh process with the project's MPI launcher.
using MPI, Test

@testset verbose = true "AMR and MPI" begin
    for (file, ranks) in (("mesh/test_ci_node_order.jl", 1),
                          ("test_amr_restart.jl", 1),
                          ("test_amr_geometry.jl", 1), ("test_amr_geometry.jl", 4),
                          ("test_amr_conservation.jl", 2),
                          ("test_laguerre_amr_transfer.jl", 1),
                          ("test_laguerre_corner_layer.jl", 1), ("test_laguerre_corner_layer.jl", 2))
        @testset "$file (n=$ranks)" begin
            script = joinpath(@__DIR__, file)
            julia = `$(Base.julia_cmd()) --project=$(Base.active_project())`
            cmd = `$julia $script`
            if ranks > 1
                # A mismatched launcher can silently start independent serial jobs.
                code = """
                    using MPI
                    MPI.Initialized() || MPI.Init()
                    @assert MPI.Comm_size(MPI.COMM_WORLD) == $ranks
                    include($(repr(script)))
                    """
                cmd = `$(MPI.mpiexec()) -n $ranks $julia -e $code`
            end
            @test success(pipeline(cmd; stdout=stdout, stderr=stderr))
        end
    end
end
