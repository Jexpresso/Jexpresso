# Following a run from another program

Jexpresso can report the progress of a run in a small text file, so that a script or a graphical interface can follow it without reading the log. This is off by default. There are two ways to turn it on:

* set `:lstatus_file => true` in `user_inputs.jl`. The file is `status.jsonl` in the output directory, and starts once that directory has been created;
* set the environment variable `JEXPRESSO_STATUS_FILE` to the path of the file. It then covers the whole run, including errors in the case files. This is the better choice for a program that launches Jexpresso, and it wins if both are given.

An existing file is replaced. Each line is one JSON object with the keys `event` and `time` (local date and time with the offset from UTC, in ISO 8601 format):

| `event` | Other keys |
|---|---|
| `run_start` | `format` (version of this format, now 1), `equations`, `case`, `ranks`, `pid` (of rank 0) |
| `phase` | `phase`: `inputs`, `compile`, `mesh`, `initialize`, `setup`, `warmup`, `time_loop`, `mesh_adaptation`, `solve` or `finalize` |
| `output_dir` | `dir` |
| `progress` | `step`, `t`, `tend`, `wall_s` (seconds since the first step), `eta_s` (estimated seconds left, or `null`) |
| `output` | `kind` (`solution` or `restart`), `format`, `t`, `index`, `dir`, `file` (the `.pvtu` to open for VTK, otherwise `null`) |
| `error` | `rank`, `message` |
| `run_end` | |

For example:

```json
{"event":"progress","time":"2027-01-01T04:19:11.321-06:00","step":412,"t":0.0412,"tend":0.2,"wall_s":3.1,"eta_s":11.9}
```

* `progress` is written at most once per second, and at the last step.
* A run that completes ends with `run_end`, and a run that fails ends with `error`. More than one rank may report an error. A file with neither belongs to a run that is still going or that was killed, for example for lack of memory.
* `progress` and `output` are reported by the standard time loop, with or without adaptive mesh refinement. Spherical-shell, linear-solve and radiation-only runs report the other events, with the phase `solve` while they compute.
