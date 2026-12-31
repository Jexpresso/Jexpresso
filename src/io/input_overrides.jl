#---------------------------------------------------------------------------------
# src/io/input_overrides.jl — change a deck's values without editing the deck.
#
# An overrides file is a flat TOML file whose keys are the keys of
# user_inputs.jl. run.jl merges it right after user_inputs(), BEFORE
# mod_inputs_user_inputs! fills the defaults: some defaults are derived from
# other inputs (:radiation_time_step from :Δt, for one), so merging any later
# would leave them computed from the deck's value rather than the override.
#
# This file is deliberately free of Jexpresso types: test/test_input_overrides.jl
# includes it in a bare Julia, with no package instantiation.
#---------------------------------------------------------------------------------
using TOML

"Longest collection written out in full to `resolved_inputs.toml`."
const MAX_RESOLVED_LENGTH = 1000

"""
    parse_input_overrides(text) -> Dict{Symbol,Any}

Parse the text of an overrides file. Keys go through Julia's own parser, so that
a `"µ"` typed as the micro sign names the same input as the deck's `:μ`.
"""
function parse_input_overrides(text::AbstractString)
    overrides = Dict{Symbol,Any}()
    for (name, value) in TOML.parse(text)
        key = Meta.parse(name; raise = false)
        key isa Symbol || throw(ArgumentError("input overrides: \"$name\" is not a valid input name"))
        startswith(name, "_") &&
            throw(ArgumentError("input overrides: \"$name\" is internal to Jexpresso and cannot be set"))
        haskey(overrides, key) &&
            throw(ArgumentError("input overrides: \"$key\" is given twice"))
        overrides[key] = value
    end
    return overrides
end

_is_number(x) = x isa Real && !(x isa Bool)

"Replace a TOML value by one of the same kind as `deck_value`, or throw an ArgumentError."
function _match_deck_kind(value, deck_value)
    mismatch(expected) = throw(ArgumentError("expected $expected, got $(repr(value))"))

    if deck_value isa Bool
        value isa Bool || mismatch("true or false")
        return value
    elseif deck_value isa AbstractString
        value isa AbstractString || mismatch("a string")
        return value
    elseif deck_value isa Symbol
        value isa AbstractString || mismatch("a string")
        return Symbol(value)
    elseif deck_value isa Real
        # A list is accepted: keys such as :diagnostics_at_times take either form.
        value isa AbstractVector && return value
        _is_number(value) || mismatch("a number")
        # `tend = 1` must not turn a Float64 input into an Int. The converse is
        # left alone: a deck writing `:tend => 10` does not mean integers only.
        return deck_value isa AbstractFloat ? oftype(deck_value, value) : value
    elseif deck_value isa Union{AbstractArray, Tuple}
        value isa AbstractVector || mismatch("a list, as in [1.0, 2.0]")
        if !isempty(deck_value) && all(x -> x isa AbstractFloat, deck_value)
            all(_is_number, value) || mismatch("a list of numbers")
            value = Float64.(value)
        end
        return deck_value isa Tuple ? Tuple(value) : value
    elseif deck_value === nothing
        return value
    end
    throw(ArgumentError("the deck sets it to a Julia object ($(nameof(typeof(deck_value)))), " *
                        "which can only be changed in user_inputs.jl"))
end

"""
    apply_input_overrides!(inputs, overrides) -> Vector{String}

Merge `overrides` into the deck's `inputs` and return one line per change, for the
log. A value must be of the same kind as the one the deck sets; a key the deck does
not set is taken as it is written. All problems are reported in a single
`ArgumentError`, and `inputs` is left untouched if there are any.
"""
function apply_input_overrides!(inputs::AbstractDict, overrides::AbstractDict)
    accepted = Dict{Symbol,Any}()
    changes  = String[]
    problems = String[]
    for key in sort!(collect(keys(overrides)))
        value = overrides[key]
        in_deck = haskey(inputs, key)
        try
            value isa Union{Bool, Real, AbstractString, AbstractVector} ||
                throw(ArgumentError("only numbers, strings, true/false and lists are supported"))
            accepted[key] = in_deck ? _match_deck_kind(value, inputs[key]) : value
            push!(changes, string(":", key, " => ", repr(accepted[key]), in_deck ?
                                  " (deck: $(_short_repr(inputs[key])))" : " (not set in the deck)"))
        catch err
            err isa ArgumentError || rethrow()
            push!(problems, string(":", key, ": ", err.msg))
        end
    end
    isempty(problems) ||
        throw(ArgumentError("input overrides:\n  " * join(problems, "\n  ")))
    merge!(inputs, accepted)
    return changes
end

function _short_repr(value)
    text = repr(value; context = (:compact => true, :limit => true))
    return length(text) > 200 ? first(text, 200) * "…" : text
end

"The TOML form of an input value, or `nothing` if it has none (solvers, backends, …)."
function _toml_value(value)
    value isa Bool           && return value
    value isa Integer        && return typemin(Int64) <= value <= typemax(Int64) ? Int64(value) : nothing
    value isa AbstractFloat  && return Float64(value)
    value isa AbstractString && return String(value)
    value isa Symbol         && return String(value)
    if value isa Union{AbstractVector, Tuple} && length(value) <= MAX_RESOLVED_LENGTH
        items = Any[_toml_value(x) for x in value]
        return any(isnothing, items) ? nothing : items
    end
    return nothing
end

"""
    write_resolved_inputs(path, inputs; run_info = Dict())

Record what a run actually used, once the deck, the overrides and the defaults have
been combined. Values TOML can hold go under `[inputs]`; Julia objects, such as the
ODE solver, go under `[julia_values]` as text. Jexpresso's internal keys (leading
underscore) are left out.
"""
function write_resolved_inputs(path::AbstractString, inputs::AbstractDict; run_info = Dict{String,Any}())
    plain, objects = Dict{String,Any}(), Dict{String,Any}()
    for (key, value) in inputs
        name = String(key)
        startswith(name, "_") && continue
        converted = _toml_value(value)
        if converted === nothing
            objects[name] = _short_repr(value)
        else
            plain[name] = converted
        end
    end
    open(path, "w") do io
        println(io, "# Inputs this run used: user_inputs.jl + overrides + defaults. Written by Jexpresso.")
        TOML.print(io, Dict("run" => run_info, "inputs" => plain, "julia_values" => objects); sorted = true)
    end
    return path
end
