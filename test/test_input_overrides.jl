#---------------------------------------------------------------------------------
# test/test_input_overrides.jl — the TOML overrides file of run_case(; overrides).
#
#   julia test/test_input_overrides.jl
#
# NO `using Jexpresso`: src/io/input_overrides.jl is free of Jexpresso types, so
# this runs in a bare Julia in a few seconds.
#---------------------------------------------------------------------------------
using Test

include(joinpath(@__DIR__, "..", "src", "io", "input_overrides.jl"))

struct FakeSolver end   # stands in for SSPRK53(), CPU(), DSGS(), …

fake_deck() = Dict{Symbol,Any}(
    :tend => 0.2, :nelx => 100, :lvisc => true, :outformat => "png", :scheme => :cg,
    :μ => [1.0, 1.0, 1.0], :diagnostics_at_times => (0:0.02:0.2), :span => (0.0, 1.0),
    :ode_solver => FakeSolver(), :unset => nothing)

function overridden(text)
    inputs = fake_deck()
    apply_input_overrides!(inputs, parse_input_overrides(text))
    return inputs
end

@testset "input overrides" begin
    @testset "values keep the deck's kind" begin
        @test overridden("tend = 1")[:tend] === 1.0
        @test overridden("nelx = 50")[:nelx] === 50
        @test overridden("lvisc = false")[:lvisc] === false
        @test overridden("scheme = \"dg\"")[:scheme] === :dg
        @test overridden("span = [0, 2]")[:span] === (0.0, 2.0)
        @test overridden("diagnostics_at_times = [0, 1]")[:diagnostics_at_times] == [0.0, 1.0]
        @test overridden("tend = [0.1, 0.2]")[:tend] == [0.1, 0.2]
        @test overridden("unset = 3")[:unset] === 3
        @test overridden("newkey = \"x\"")[:newkey] == "x"
    end

    @testset "Greek keys" begin
        @test overridden("\"\u03bc\" = [2, 2, 2]")[:μ] == [2.0, 2.0, 2.0]
        @test overridden("\"\u00b5\" = [2, 2, 2]")[:μ] == [2.0, 2.0, 2.0]   # micro sign
        @test_throws "given twice" parse_input_overrides("\"\u03bc\" = 1\n\"\u00b5\" = 2")
    end

    @testset "rejected" begin
        for text in ("tend = \"long\"", "tend = true", "lvisc = 1", "outformat = 3",
                     "\"μ\" = 1.0", "\"μ\" = [1.0, \"a\"]", "ode_solver = \"RK4\"",
                     "[table]\na = 1", "when = 2026-01-01")
            @test_throws ArgumentError overridden(text)
        end
        @test_throws "internal" parse_input_overrides("_case_dir = \"x\"")
        @test_throws "not a valid input name" parse_input_overrides("\"a b\" = 1")

        # Every problem is reported at once, and the deck is left alone.
        inputs = fake_deck()
        err = try
            apply_input_overrides!(inputs, parse_input_overrides("lvisc = 1\nnelx = 7\noutformat = 3"))
        catch e
            e
        end
        @test occursin(":lvisc", err.msg) && occursin(":outformat", err.msg)
        @test inputs[:nelx] == 100
    end

    @testset "log lines" begin
        lines = apply_input_overrides!(fake_deck(), parse_input_overrides("tend = 0.1\nnewkey = 1"))
        @test lines == [":newkey => 1 (not set in the deck)", ":tend => 0.1 (deck: 0.2)"]
    end

    @testset "resolved inputs round-trip" begin
        mktempdir() do dir
            inputs = merge(fake_deck(), Dict(:_case_dir => "x", :small => 1.0f0, :big => Inf,
                                             :nop => Int8(4), :path => "a\\b \"c\""))
            path = write_resolved_inputs(joinpath(dir, "resolved_inputs.toml"), inputs;
                                         run_info = Dict("case" => "sod1d"))
            saved = TOML.parsefile(path)
            @test saved["run"]["case"] == "sod1d"
            @test saved["inputs"]["tend"] === 0.2
            @test saved["inputs"]["nop"] === 4
            @test saved["inputs"]["small"] === 1.0
            @test saved["inputs"]["big"] === Inf
            @test saved["inputs"]["μ"] == [1.0, 1.0, 1.0]
            @test saved["inputs"]["diagnostics_at_times"] == collect(0:0.02:0.2)
            @test saved["inputs"]["path"] == "a\\b \"c\""
            @test haskey(saved["julia_values"], "ode_solver")
            @test !haskey(saved["inputs"], "_case_dir")
        end
    end
end
