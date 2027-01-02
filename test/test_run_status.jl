#=
 Unit tests of the run status file (src/io/run_status.jl). Bare Julia:

     julia test/test_run_status.jl
=#
module RunStatusTests

using Test

include(joinpath(@__DIR__, "..", "src", "io", "run_status.jl"))

struct VTK end

# Enough of a JSON reader for the flat objects the status file holds.
function parse_line(line)
    @assert startswith(line, "{") && endswith(line, "}")
    token  = r"\"((?:[^\"\\]|\\.)*)\":(\"(?:[^\"\\]|\\.)*\"|[^,}]+)[,}]"
    fields = Dict{String,Any}()
    position = 2
    while position <= lastindex(line)
        m = match(token, line, position)
        @assert m !== nothing && m.offset == position "not JSON: $line"
        value = m[2]
        fields[m[1]] = value == "null" ? nothing : value == "true" ? true : value == "false" ? false :
                       startswith(value, "\"") ? unescape_string(value[2:prevind(value, lastindex(value))]) :
                       parse(Float64, value)
        position += ncodeunits(m.match)
    end
    return fields
end
read_status(path) = parse_line.(readlines(path))
events(path)      = [line["event"] for line in read_status(path)]

in_tempdir(f) = mktempdir(dir -> f(joinpath(dir, "sub", "status.jsonl")))

@testset "run status" begin
    @testset "off by default" begin
        @test !status_enabled()
        status_phase(:mesh); status_time_loop(1.0); status_step(0.1); status_error("x"); status_finish()
        @test !status_enabled()
    end

    @testset "a complete run" begin
        in_tempdir() do path
            status_start(path, 0; case = "sod1d", ranks = 2)
            status_phase(:mesh)
            status_output(:solution, VTK(), 0.5, 3, "out"; file = "iter_3.pvtu")
            status_finish()
            @test !status_enabled()
            lines = read_status(path)
            @test events(path) == ["run_start", "phase", "output", "run_end"]
            @test lines[1]["format"] == STATUS_FORMAT && lines[1]["ranks"] == 2 && lines[1]["case"] == "sod1d"
            @test all(line -> occursin(r"^\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d\.\d{3}[+-]\d\d:\d\d$", line["time"]), lines)
            @test lines[3]["format"] == "vtk" && lines[3]["dir"] == abspath("out")
            @test lines[3]["t"] == 0.5 && lines[3]["index"] == 3 && lines[3]["file"] == "iter_3.pvtu"

            status_start(path, 0)          # a second run replaces the file
            @test events(path) == ["run_start"]
            status_finish()
        end
    end

    @testset "progress" begin
        in_tempdir() do path
            status_start(path, 0)
            status_time_loop(10.0)
            status_step(1.0; now = 100.0)
            status_step(2.0; now = 100.5)  # too soon
            status_step(3.0; now = 104.0)
            status_step(10.0; now = 104.1) # the last step is always reported
            steps = filter(line -> line["event"] == "progress", read_status(path))
            @test [s["step"]   for s in steps] == [1, 3, 4]
            @test [s["wall_s"] for s in steps] ≈ [0, 4, 4.1]
            @test steps[1]["eta_s"] === nothing
            @test steps[2]["eta_s"] ≈ 14   # 2 time units took 4 s, 7 remain
            @test steps[3]["eta_s"] == 0
            status_time_loop(10.0)         # starts counting again
            status_step(1.0; now = 200.0)
            @test read_status(path)[end]["step"] == 1
            status_finish()
        end
    end

    @testset "errors" begin
        in_tempdir() do path
            status_start(path, 0)
            status_error(LoadError("run.jl", 1, LoadError("drivers.jl", 2, ErrorException("bad \"mesh\"\nC:\\x\tμ"))))
            status_phase(:time_loop)
            status_finish()                # a failed run never reports run_end
            @test events(path) == ["run_start", "error"]
            @test read_status(path)[2]["message"] == "bad \"mesh\"\nC:\\x\tμ"

            status_start(path, 0)
            status_start(path, 3)          # another rank reports only its error
            status_phase(:mesh); status_time_loop(1.0); status_step(0.1)
            status_error("rank 3 failed")
            @test events(path) == ["run_start", "error"]
            @test read_status(path)[2]["rank"] == 3
        end
    end

    @testset "values JSON cannot hold" begin
        @test _status_json(NaN) == _status_json(Inf) == _status_json(nothing) == "null"
        @test _status_json(1f-3) == string(Float64(1f-3))
        @test _status_json("\x01") == "\"\\u0001\""
        @test _status_json("a\xffb") == "\"a\ufffdb\""
    end

    @testset "an unwritable file does not stop the run" begin
        mktempdir() do dir
            blocker = joinpath(dir, "file"); write(blocker, "")
            @test_logs (:warn,) status_start(joinpath(blocker, "status.jsonl"), 0)
            @test !status_enabled()
            path = joinpath(dir, "status.jsonl")
            status_start(path, 0)
            rm(path); mkdir(path)          # fails later, during the run
            @test_logs (:warn,) status_phase(:mesh)
            @test !status_enabled()
        end
    end
end

end # module
