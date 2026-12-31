# Running the CI locally before opening a pull request

Every pull request to `master` runs the Jexpresso CI on GitHub. This guide
shows how to run the same checks on your own machine first, so that your PR is
green when you open it.

**The short version**, once you are [set up](#1-one-time-setup). Run these from
the root of the repository:

| Step | Command | Time |
|---|---|---|
| [Quick checks](#3-quick-checks) | four `julia test/...` commands | under 1 min |
| [The cases you touched](#4-run-the-cases-your-change-affects) | `julia --project=. test/runtests.jl <EQS>/<CASE>` | 2–6 min each |
| [The full suite](#5-run-the-full-suite) | `Pkg.test` with the CI flags | about 1.5 h |

Open the PR when the full suite ends with `Jexpresso tests passed`.

## What GitHub runs on a PR

| Workflow | Job | What it checks |
|---|---|---|
| [CI](.github/workflows/CI.yml) | Validate CI registry + POD unit tests | The list of cases is consistent with the repository; quick unit tests |
| [CI](.github/workflows/CI.yml) | Julia 1.11 - ubuntu-latest - x64 | The full suite: AMR and MPI tests, then every case in [`test/ci_cases.jl`](test/ci_cases.jl), compared with its reference solution in `test/CI-ref/` |
| [Documentation](.github/workflows/Documentation.yml) | Build and deploy documentation | The documentation builds |

The Benchmarks workflow does not run on pull requests.

## 1. One-time setup

You need **Julia 1.11** (the version CI uses) and Git. With
[juliaup](https://github.com/JuliaLang/juliaup):

```bash
juliaup add 1.11
```

```bash
juliaup default 1.11
```

Then follow [INSTALL.md](INSTALL.md) §1 and §3. The steps below are the part
that matters for CI. If you have already installed Jexpresso, check that your
JeGeom checkout is still at the pinned revision (next step) and go to
[section 2](#2-bring-your-branch-up-to-date).

**Get JeGeom at the revision CI uses.** Clone it next to `Jexpresso/`, and run
this from inside `Jexpresso/`:

```bash
git clone https://github.com/Jexpresso/JeGeom.jl.git ../JeGeom.jl
```

```bash
ref=$(awk '$1 == "ref:" {print $2}' .github/actions/setup-jegeom/action.yml)
git -C ../JeGeom.jl fetch origin
git -C ../JeGeom.jl checkout --detach "$ref"
```

Repeat the second block whenever the pinned revision changes on `master`.

**Install the dependencies:**

```bash
JULIA_PKG_PRECOMPILE_AUTO=0 julia --project=. -e '
    using Pkg
    Pkg.develop(path="../JeGeom.jl")
    Pkg.instantiate()'
```

**Build and precompile** (about 15 minutes on 4 cores, the first time only):

```bash
julia --project=. -e 'using Pkg; Pkg.build(); Pkg.precompile()'
```

This can leave `profile.pb.gz` and `alloc-profile.pb.gz` in the repository root.
Do not commit them; you can delete them.

**MPI:** some tests launch 2 and 4 MPI ranks. Without any configuration,
MPI.jl uses the MPI it downloads itself, which is what CI does, and there is
nothing to install. On macOS, also apply the hostname fix in
[INSTALL.md §5.5](INSTALL.md#55-macos-hostname-fix-mpich-and-mpich_jll).

You do **not** need the `JexpressoMeshes` repository: CI cases use only meshes
committed in this one.

## 2. Bring your branch up to date

GitHub tests your branch **merged with the current `master`**, so test that
combination locally too. With `origin` pointing to `Jexpresso/Jexpresso` (if
you work from a fork, use the name of the remote that does, often `upstream`):

```bash
git fetch origin
```

```bash
git merge origin/master
```

Then commit your work and check that nothing is left out:

```bash
git status --ignored
```

The tests run on the files on your disk, but GitHub sees only what you
committed. A forgotten file passes locally and fails in CI. Pay attention to
**new meshes**: `.gitignore` hides `problems/**/*.msh`, so a mesh that a new CI
case needs must be added with `git add -f`.

## 3. Quick checks

These are the first CI job. They need no installed packages, so run them often:

```bash
julia test/ci_cases.jl validate
```

```bash
julia test/test_pod.jl
```

```bash
julia test/test_pod_benchmark.jl
```

```bash
julia test/test_input_overrides.jl
```

The first must print `CI registry OK`. The others must end with a `Test
Summary` that has no `Fail` or `Error` column.

## 4. Run the cases your change affects

List the registered cases:

```bash
julia test/ci_cases.jl list
```

Run one:

```bash
julia --project=. test/runtests.jl CompEuler/theta
```

Or several, separated by spaces:

```bash
julia --project=. test/runtests.jl CompEuler/sod1d AdvDiff/kopriva
```

If you changed AMR, restart, mesh or MPI code, run those tests too. Selecting
cases by name leaves them out:

```bash
julia --project=. test/ci_amr.jl
```

These runs are for fast feedback. They do not replace the full suite: a change
in shared code under `src/` can break a case you did not expect.

## 5. Run the full suite

This is the second CI job, with the same Julia flags as on GitHub:

```bash
julia --project=. -e '
    using Pkg
    Pkg.test(; coverage=false,
               julia_args=["--check-bounds=auto", "--depwarn=no"])'
```

Expect about 1.5 hours, which is what it takes on the GitHub runner. To keep a
log you can search afterwards, add ` 2>&1 | tee ci.log` to the end of the
command, and do not commit `ci.log`.

> **Why not plain `Pkg.test()`?** It runs the same tests, but by default Pkg
> adds `--check-bounds=yes --depwarn=yes`. That precompiles all the
> dependencies again and slows the solver down considerably. CI turns both off.

### Did it pass?

A successful run ends like this:

```
Test Summary:                                 | Pass  Total      Time
Jexpresso CI suite                            |  132    132  86m41.2s
  AMR and MPI                                 |    5      5   4m17.9s
  CompEuler/theta                             |    6      6   2m24.0s
  ...
     Testing Jexpresso tests passed
```

Check that:

- the last line is `Jexpresso tests passed`;
- the summary has no `Fail` or `Error` column;
- there is no `Broken` column. It marks a case with no reference solution: the
  case ran, but nothing was compared.

The number of tests grows as cases are added, so yours may differ.

## 6. Build the documentation

Do this if you changed `docs/`, a docstring or an exported name. First set up the
documentation environment:

```bash
JULIA_PKG_PRECOMPILE_AUTO=0 julia --project=docs -e '
    using Pkg
    Pkg.develop([PackageSpec(path="../JeGeom.jl"), PackageSpec(path=pwd())])
    Pkg.instantiate()'
```

Then build:

```bash
julia --project=docs/ docs/make.jl
```

It must finish without an `ERROR`; warnings are expected. The pages are in `docs/build/`; open
`docs/build/index.html` to read them. Nothing is published from your machine.

The setup step rewrites `docs/Project.toml`, which is tracked by Git: it adds
two local packages and removes the comments. Do not commit that. Undo it when
you have finished, and repeat the setup before the next build:

```bash
git restore docs/Project.toml
```

If you are changing `docs/Project.toml` on purpose, commit your edit before the
setup step, so that this command brings it back.

## 7. When something fails

Search the output for the first `Error` or `Test Failed`. The per-case lines in
the summary tell you which case to run again on its own (section 4).

| What you see | What it means | What to do |
|---|---|---|
| `field 'q' differs from the reference beyond atol=...` | Your change altered the solution | If you did not intend it, it is a bug: fix it. If you did, see below |
| `the solver returned without writing any HDF5 output` | The run never reached its end time | Look above it for `Instability detected. Aborting` |
| `the run process exited with a failure` | The case crashed | The Julia error is above that line |
| `ERROR: ... mesh ... does not exist` from `validate` | A deck points to a mesh that is not in the repository | Commit the mesh next to the deck; see [the test suite guide](test/CIdescription.md#if-the-case-reads-a-gmsh-mesh) |
| `ERROR: ... is not in CI_CASES` from `validate` | There is a reference solution for a case CI never runs | Register the case, or delete its reference |
| Package resolution or `JeGeom` errors | JeGeom is missing or at another revision | Repeat [section 1](#1-one-time-setup) |
| `Unable to automatically determine remote for main repo` in the documentation build | Your `origin` remote is not a GitHub URL | Fix it with `git remote set-url origin <GitHub URL>` |
| The MPI tests hang or abort | The MPI library and launcher do not match | Run `bash tools/check_mpi_setup.sh`; see [INSTALL.md §5.7](INSTALL.md#57-troubleshooting) |

To check whether a failure comes from your change, run the same case on an
up-to-date `master`. If it fails there too, open an issue.

### If the solution was meant to change

Regenerate the reference for the affected cases only:

```bash
julia --project=. test/generate_ci_ref.jl CompEuler/theta
```

Commit the files it changes in `test/CI-ref/`, and explain in the PR why the
answer moved. **Never regenerate a reference just to make a failing test
pass**: the reference is the definition of the correct answer.

### If it passes locally but fails on GitHub

- **A file is missing from the commit.** Go back to
  [section 2](#2-bring-your-branch-up-to-date).
- **`master` has moved.** Merge it again and rerun the failing case.
- **A tolerance is exceeded by a small amount.** Results can differ slightly
  between CPUs and operating systems, mostly when a reference was generated on
  macOS. See
  [Checking a reference across platforms](test/CIdescription.md#checking-a-reference-across-platforms).

## Checklist before you open the PR

- [ ] My branch contains the latest `master`, and all my work is committed.
- [ ] The four quick checks pass.
- [ ] The full suite ends with `Jexpresso tests passed`.
- [ ] The documentation builds, if I changed it.
- [ ] New features have a test. To add a case to CI, see
      [Add a new test to CI](test/CIdescription.md#add-a-new-test-to-ci).
- [ ] Any change in `test/CI-ref/` is intended and explained in the PR.
- [ ] I have read [CONTRIBUTING.md](CONTRIBUTING.md) and the
      [review checklist](.github/review-checklist.md).
