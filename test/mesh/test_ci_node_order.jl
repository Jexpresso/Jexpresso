# julia --project=. test/mesh/test_ci_node_order.jl
using Test, HDF5
include(joinpath(@__DIR__, "..", "ci_compare.jl"))

@testset "AMR node order" begin
    mktempdir() do dir
        ref = [2. 0. 1. 1.; 0. 0. 1. 1.]
        reorder = [2, 3, 1, 4]
        gen = ref[:, reorder]
        gen[2, 1] += 1e-12
        layout = joinpath(dir, "gridap.order")
        open(io -> CICompare.write_gridap_order(io, ref), layout, "w")
        idx = CICompare.match_nodes(gen, nothing, layout)
        @test idx == invperm(reorder)
        @test CICompare.match_nodes(gen, ref, layout) == idx
        @test_throws ErrorException CICompare.match_nodes(gen[:, 1:3], nothing, layout)
        @test_throws ErrorException CICompare.match_nodes(gen[:, [1, 2, 3, 3]], nothing, layout)
        @test_throws ErrorException CICompare.match_nodes(gen .+ 1, ref, layout)
        write(layout, "invalid\n1 2 3 3\n")
        @test_throws ErrorException CICompare.match_nodes(gen, nothing, layout)

        function fields(name, q, qe)
            path = joinpath(dir, name)
            h5open(path, "w") do file
                write(file, "q", q)
                write(file, "qe", qe)
            end
            return path
        end
        q = [3., 4., 5., 5.]
        qe = [1., 2., 3., 3.]
        original = fields("ref.h5", q, qe)
        matches(path) = CICompare.compare_h5_files(original, path; order=idx)
        @test matches(fields("good.h5", q[reorder], qe[reorder]))
        # The same values at the wrong locations must still fail.
        @test_logs (:error, r"field 'q'") !matches(fields("bad.h5", q, qe[reorder]))
        @test_logs (:error, r"field 'qe'") !matches(fields("bad.h5", q[reorder], qe))
    end
end
