#---------------------------------------------------------------------------------
# test/test_input_schema.jl — src/io/input_schema.jl must keep describing the code.
#
#   julia test/test_input_schema.jl
#
# NO `using Jexpresso`: the sources and the decks are parsed, never run, so this
# needs no package instantiation. Values a deck computes are not checked.
#---------------------------------------------------------------------------------
using Test

const ROOT = normpath(joinpath(@__DIR__, ".."))
include(joinpath(ROOT, "src", "io", "input_schema.jl"))
include(joinpath(ROOT, "src", "io", "input_checks.jl"))

function julia_files(dirs...)
    files = String[]
    for dir in dirs, (folder, _, names) in walkdir(joinpath(ROOT, dir)), name in names
        endswith(name, ".jl") && push!(files, joinpath(folder, name))
    end
    return files
end

parse_file(path) = Meta.parseall(read(path, String); filename = path)

"Call `f` on every expression below `x`."
function walk(f, x)
    x isa Expr || return
    f(x)
    foreach(a -> walk(f, a), x.args)
end

quoted_symbol(x) = x isa QuoteNode && x.value isa Symbol ? x.value : nothing
is_call(x, name) = x isa Expr && x.head === :call && x.args[1] === name

"The key `k` if `x` is `name[:k]`."
function indexed_key(x)
    x isa Expr && x.head === :ref && length(x.args) == 2 || return nothing
    key = quoted_symbol(x.args[2])
    return key === nothing ? nothing : key
end

#
# Defaults: `inputs[:k] = v` under `if !haskey(inputs, :k)`, or in the else branch
# of `if haskey(inputs, :k)`, the calls `mod_inputs_check(inputs, :k, v, …)`, and `get(inputs, :k, v)` anywhere in src/.
# The first one found wins, as it does in a run.
#
function code_defaults()
    defaults = Dict{Symbol,Any}()
    walk(parse_file(joinpath(ROOT, "src", "io", "mod_inputs.jl"))) do x
        if x.head === :if
            condition, branch = x.args[1], x.args[2]
            if is_call(condition, :!)
                condition = condition.args[2]
            else
                branch = length(x.args) == 3 ? x.args[3] : nothing
            end
            is_call(condition, :haskey) || return
            key = quoted_symbol(condition.args[3])
            walk(branch) do y
                y.head === :(=) && key !== nothing && indexed_key(y.args[1]) === key &&
                    get!(defaults, key, y.args[2])
            end
        elseif is_call(x, :mod_inputs_check) && length(x.args) == 5
            key = quoted_symbol(x.args[3])
            key === nothing || get!(defaults, key, x.args[4])
        end
    end
    for path in julia_files("src")
        walk(parse_file(path)) do x
            is_call(x, :get) && length(x.args) == 4 || return
            key = quoted_symbol(x.args[3])
            key === nothing || get!(defaults, key, x.args[4])
        end
    end
    return defaults
end

"Keys that src/ (mod_inputs.jl aside) or a case's own files read."
function keys_read()
    found = Set{Symbol}()
    for path in julia_files("src", "problems")
        basename(path) in ("mod_inputs.jl", "user_inputs.jl", "input_schema.jl") && continue
        walk(parse_file(path)) do x
            key = indexed_key(x)
            if key === nothing && (is_call(x, :get) || is_call(x, :haskey)) && length(x.args) >= 3
                key = quoted_symbol(x.args[3])
            end
            key === nothing || push!(found, key)
        end
    end
    return found
end

"Keys that src/ or problems/drivers.jl takes from `inputs` or `….inputs`."
function keys_of_inputs()
    is_inputs(x) = x === :inputs || (x isa Expr && x.head === :. && quoted_symbol(x.args[2]) === :inputs)
    found = Set{Symbol}()
    for path in [julia_files("src"); joinpath(ROOT, "problems", "drivers.jl")]
        walk(parse_file(path)) do x
            key = nothing
            if x.head === :ref && length(x.args) == 2 && is_inputs(x.args[1])
                key = quoted_symbol(x.args[2])
            elseif x.head === :call && length(x.args) >= 3 && is_inputs(x.args[2]) &&
                   x.args[1] in (:get, :haskey, :delete!, :mod_inputs_check)
                key = quoted_symbol(x.args[3])
            end
            key === nothing || push!(found, key)
        end
    end
    # Set by Jexpresso itself, not by a deck.
    return filter(k -> !startswith(String(k), "_") &&
                       !(k in (:parsed_equations, :parsed_equations_case_name)), found)
end

literal(x) = x isa Union{Number,String} ||
             (x isa Expr && x.head in (:vect, :tuple) && all(literal, x.args)) ||
             (is_call(x, :-) && length(x.args) == 2 && literal(x.args[2]))

"Is the deck expression `x` something `spec` allows? `missing` if it is computed."
function allowed(spec, x)
    if spec.kind === :julia
        x isa Expr && x.head === :call && x.args[1] isa Symbol && length(x.args) == 1 || return missing
        startswith(string(x.args[1]), "_") && return missing     # the deck's own helper function
        return string(x) in spec.choices
    end
    literal(x) || return missing
    v = eval(x)
    is_number(n) = n isa Real && !(n isa Bool)
    is_list(l)   = l isa Union{Vector,Tuple} && all(is_number, l)
    spec.kind === :bool    && return v isa Bool
    spec.kind === :integer && return v isa Integer && !(v isa Bool)
    spec.kind === :number  && return is_number(v)
    spec.kind === :list    && return is_list(v)
    spec.kind === :number_or_list    && return is_number(v) || is_list(v)
    spec.kind in (:string, :path) && return v isa String
    return v isa String && (v in spec.choices || lowercase(v) in spec.choices)
end

# Decks known to set a value the code does not support.
const KNOWN_EXCEPTIONS = [
    # DSMAG() is declared in abstractTypes.jl, but no kernel implements it.
    ("problems/CompEuler/squall_line_experiment_LinEtAl/user_inputs.jl", :visc_model),
]

@testset "input schema" begin
    @testset "entries are well formed" begin
        keys_ = [s.key for s in INPUT_SCHEMA]
        @test allunique(keys_)
        @test input_spec(:tend).key === :tend
        @test input_spec(:no_such_input) === nothing
        groups = first.(INPUT_GROUPS)
        @test unique(s.group for s in INPUT_SCHEMA) ⊆ groups
        for s in INPUT_SCHEMA
            @testset "$(s.key)" begin
                @test s.kind in INPUT_KINDS
                @test s.level in (:basic, :expert)
                @test endswith(s.help, ".")
                @test s.kind in (:choice, :julia) ? !isempty(s.choices) : isempty(s.choices)
                @test s.needs === nothing || first(s.needs) in keys_
                # Keys named in the help must be real ones.
                named = [Symbol(m[1]) for m in eachmatch(r"(?<!\w):([^\W\d]\w*)", s.help)]
                @test all(k -> k in keys_ || k === :lambda_mount, named)
            end
        end
    end

    @testset "defaults agree with the code" begin
        defaults = code_defaults()
        for s in INPUT_SCHEMA
            @testset "$(s.key)" begin
                expr = get(defaults, s.key, nothing)
                if s.default === nothing
                    # Either no default at all, or one the schema must explain.
                    @test s.key in (:lread_gmsh, :gmsh_filename, :nelx, :xmin, :xmax,
                                    :mount_type, :stretch_factor)
                elseif s.default isa Derived
                    @test !(expr isa Union{Number,String})
                elseif s.kind === :julia
                    @test string(expr) == s.default
                elseif s.key === :interpolation_nodes
                    @test string(expr) == "LGL()" && s.default == "lgl"
                elseif s.key === :nop
                    @test expr == :(Int8(4)) && s.default == 4
                else
                    @test expr !== nothing && eval(expr) == s.default
                end
            end
        end
    end

    @testset "every key is read" begin
        read_somewhere = keys_read()
        for s in INPUT_SCHEMA
            @testset "$(s.key)" begin
                @test s.key in read_somewhere
            end
        end
    end

    @testset "every key the code reads is listed" begin
        found    = keys_of_inputs()
        unlisted = sort!(filter(!is_known_input, collect(found)))
        stale    = sort!(collect(setdiff(OTHER_INPUT_KEYS, found)))
        isempty(unlisted) || println("Add to input_schema.jl or input_checks.jl: ", unlisted)
        isempty(stale)    || println("No longer read, remove from input_checks.jl: ", stale)
        @test isempty(unlisted)
        @test isempty(stale)
        @test isempty(intersect(OTHER_INPUT_KEYS, [s.key for s in INPUT_SCHEMA]))
        @test length(found) > 300     # the scan itself still works
    end

    @testset "inputs nothing reads are reported" begin
        mktempdir() do dir
            write(joinpath(dir, "initialize.jl"), "f(inputs) = get(inputs, :my_amplitude, 1.0)")
            write(joinpath(dir, "user_inputs.jl"), "user_inputs() = Dict(:my_unread_input => 1)")
            inputs = Dict{Symbol,Any}(:tend => 1.0, :radiation_time_step => 1.0, :_internal => 1,
                                      :my_amplitude => 2.0)
            @test isempty(unused_inputs(inputs, dir))
            @test isempty(sprint(io -> warn_unused_inputs(inputs, dir; io)))

            for (typed, meant) in (:tned => :tend, :dt => :Δt, :mu => :μ, :Tend => :tend,
                                   :lvsic => :lvisc, :outfromat => :outformat,
                                   :my_unread_input => nothing, :νx => nothing)
                @test unused_inputs(merge(inputs, Dict(typed => 1)), dir) == [typed => meant]
            end
            text = sprint(io -> warn_unused_inputs(merge(inputs, Dict(:tned => 1, :νx => 1)), dir; io))
            @test occursin(":tned   (did you mean :tend?)\n", text)
            @test occursin(":νx\n", text)
        end
    end

    @testset "decks use allowed values" begin
        checked, wrong = 0, String[]
        for path in julia_files("problems", joinpath("test", "CI-runs"))
            basename(path) == "user_inputs.jl" || continue
            walk(parse_file(path)) do x
                is_call(x, :(=>)) || return
                spec = input_spec(something(quoted_symbol(x.args[2]), :none))
                # The list of ODE solvers is only a selection.
                (spec === nothing || spec.key === :ode_solver) && return
                (relpath(path, ROOT), spec.key) in KNOWN_EXCEPTIONS && return
                ok = allowed(spec, x.args[3])
                ok === missing && return
                checked += 1
                ok || push!(wrong, "$(relpath(path, ROOT)): :$(spec.key) => $(x.args[3])")
            end
        end
        foreach(println, wrong)
        @test isempty(wrong)
        @test checked > 1000     # the scan itself still works
    end
end
