#!/bin/bash

JULIA=$(command -v julia || "${SHELL:-/bin/zsh}" -ic "which julia" 2>/dev/null | tail -n1 | awk '{print $NF}')

if [[ ! -x "$JULIA" ]]; then
    echo "Error: julia not found or not executable: '$JULIA'" >&2
    exit 1
fi

export JEGEOM_PATH="${JEGEOM_PATH:-../JeGeom.jl}"
if [[ ! -f "$JEGEOM_PATH/Project.toml" ]]; then
    echo "Set JEGEOM_PATH to a JeGeom.jl checkout (see INSTALL.md)." >&2
    exit 1
fi

"$JULIA" --project=. -e 'ENV["JULIA_PKG_PRECOMPILE_AUTO"]=0; using Pkg; Pkg.develop(path=abspath(ENV["JEGEOM_PATH"])); Pkg.instantiate()'

"$JULIA" --project=. -e 'using Pkg; Pkg.precompile()'
