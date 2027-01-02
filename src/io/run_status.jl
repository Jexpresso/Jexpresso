#=============================================================================
 run_status.jl -- machine-readable progress of a run, for a GUI or a script.

 Off by default. Turned on by either of
     JEXPRESSO_STATUS_FILE=<path>     reports from the start of the run
     :lstatus_file => true            writes <output_dir>/status.jsonl, and
                                      starts once that directory exists
 The environment variable wins if both are given.

 The file holds one JSON object per line. Every line has "event" and "time"
 (local date and time); docs/src/tutorials/run_status.md lists the events.

 Rank 0 writes the file. The other ranks only add a line if they fail with an
 error, because rank 0 may then never return from a collective. Nothing here is
 an MPI call, so reporting cannot make a run hang, and a file that cannot be
 written turns reporting off instead of stopping the run.

 This file uses no Jexpresso type: test/test_run_status.jl runs in bare Julia.
=============================================================================#

const STATUS_FORMAT       = 1
const STATUS_MIN_INTERVAL = 1.0   # wall-clock seconds between progress lines

mutable struct RunStatus
    path      ::String
    rank      ::Int
    tend      ::Float64
    step      ::Int
    wall_first::Float64   # wall clock and simulated time at the end of step 1
    t_first   ::Float64
    wall_last ::Float64   # wall clock at the last progress line
end
RunStatus(path, rank) = RunStatus(path, rank, NaN, 0, NaN, NaN, -Inf)

# `nothing` when reporting is off, which makes every function below a no-op.
const RUN_STATUS = Ref{Union{Nothing,RunStatus}}(nothing)

_status_json(x::Bool)           = string(x)
_status_json(x::Integer)        = string(x)
_status_json(x::Real)           = isfinite(x) ? string(Float64(x)) : "null"   # JSON has no NaN or Inf
_status_json(::Nothing)         = "null"
_status_json(x::Symbol)         = _status_json(String(x))
function _status_json(x::AbstractString)
    io = IOBuffer()
    print(io, '"')
    for c in x
        if c == '"' || c == '\\'
            print(io, '\\', c)
        elseif c == '\n'
            print(io, "\\n")
        elseif !isvalid(c)
            print(io, '\ufffd')
        elseif c < ' '
            print(io, "\\u", string(UInt32(c); base = 16, pad = 4))
        else
            print(io, c)
        end
    end
    print(io, '"')
    return String(take!(io))
end

# Local date and time with the offset from UTC (ISO 8601), e.g.
# 2027-01-01T04:16:05.759-06:00.
function _status_time(t = time())
    seconds, ms = divrem(floor(Int, 1000t), 1000)
    offset = Libc.strftime("%z", seconds)   # such as -0600
    return string(Libc.strftime("%Y-%m-%dT%H:%M:%S", seconds), ".", lpad(ms, 3, '0'),
                  offset[1:3], ":", offset[4:5])
end

function _status_write(status::RunStatus, event, fields)
    line = string("{\"event\":", _status_json(event), ",\"time\":", _status_json(_status_time()))
    for (key, value) in pairs(fields)
        line = string(line, ",", _status_json(key), ":", _status_json(value))
    end
    try
        # Opened for each line, in append mode, so that a line added by another
        # rank is not overwritten and a killed run keeps everything it reported.
        open(io -> write(io, line * "}\n"), status.path, "a")
    catch e
        RUN_STATUS[] = nothing
        @warn "cannot write the run status file; status reporting is off" path = status.path exception = e
    end
    return nothing
end

"Start reporting to `path`, replacing the file left by an earlier run."
function status_start(path, rank; fields...)
    RUN_STATUS[] = nothing
    # A precompilation workload is not a run.
    ccall(:jl_generating_output, Cint, ()) == 1 && return nothing
    path = abspath(path)
    if rank == 0
        try
            mkpath(dirname(path))
            write(path, "")
        catch e
            @warn "cannot create the run status file; status reporting is off" path exception = e
            return nothing
        end
    end
    RUN_STATUS[] = RunStatus(path, rank)
    status_event(:run_start; format = STATUS_FORMAT, fields...)
    return nothing
end

status_enabled() = RUN_STATUS[] !== nothing

"Report an event from rank 0."
function status_event(event; fields...)
    status = RUN_STATUS[]
    (status === nothing || status.rank != 0) && return nothing
    return _status_write(status, event, fields)
end

status_phase(name) = status_event(:phase; phase = name)

"Report files written for time `t`; `file` is given when there is a single file to open."
status_output(kind, format, t, index, dir; file = nothing) =
    status_event(:output; kind = kind, format = lowercase(string(nameof(typeof(format)))),
                 t = t, index = index, dir = abspath(dir), file = file)

"Enter the time loop, with the step count and the clock at zero."
function status_time_loop(tend)
    status = RUN_STATUS[]
    status === nothing && return nothing
    status.tend       = tend
    status.step       = 0
    status.wall_first = NaN
    status.t_first    = NaN
    status.wall_last  = -Inf
    return status_phase(:time_loop)
end

"""
Count a completed step and report progress at most every STATUS_MIN_INTERVAL
seconds, plus once at the end of the run. The remaining time extrapolates the
average speed since the first step, which is left out because it may compile.
"""
function status_step(t; now = time())
    status = RUN_STATUS[]
    (status === nothing || status.rank != 0) && return nothing
    status.step += 1
    if status.step == 1
        status.wall_first = now
        status.t_first    = t
    end
    finished = t >= status.tend
    (finished || now - status.wall_last >= STATUS_MIN_INTERVAL) || return nothing
    status.wall_last = now
    wall = now - status.wall_first
    done = t - status.t_first
    eta  = finished ? 0.0 : done > 0 ? (status.tend - t) * wall / done : nothing
    return _status_write(status, :progress,
                         (step = status.step, t = t, tend = status.tend, wall_s = wall, eta_s = eta))
end

"Report why the run failed, from any rank, and stop reporting."
function status_error(message::AbstractString)
    status = RUN_STATUS[]
    status === nothing && return nothing
    _status_write(status, :error, (rank = status.rank, message = first(message, 2000)))
    RUN_STATUS[] = nothing
    return nothing
end
function status_error(e)
    while e isa LoadError   # added by each `include`
        e = e.error
    end
    return status_error(sprint(showerror, e))
end

"Report that the run completed; does nothing after an error."
function status_finish()
    status_event(:run_end)
    RUN_STATUS[] = nothing
    return nothing
end
