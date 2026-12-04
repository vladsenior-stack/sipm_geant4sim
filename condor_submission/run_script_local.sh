#!/usr/bin/env bash
set -eo pipefail

project_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
source "$project_dir/config.sh"

if [[ -r "$LOCAL_GEANT" ]]; then
    source "$LOCAL_GEANT"
    geant4_prefix="$(cd -- "$(dirname -- "$LOCAL_GEANT")/.." && pwd)"
    export CMAKE_PREFIX_PATH="$geant4_prefix${CMAKE_PREFIX_PATH:+:$CMAKE_PREFIX_PATH}"
fi

config=${1:-flags.cfg}
if [[ ! -f "$config" ]]; then
    config="$project_dir/configs/$config"
fi
if [[ ! -f "$config" ]]; then
    printf 'Cannot read config %s\n' "$config" >&2
    exit 1
fi
export SIMU_CONFIG
SIMU_CONFIG=$(realpath -- "$config")
export KRANOS_RUN_MODE=local

build_dir="$project_dir/build"
mkdir -p "$build_dir"
log=$(mktemp "$build_dir/sim.XXXXXX.log")
cmake -S "$project_dir" -B "$build_dir" 2>&1 | tee -a "$log"
cmake --build "$build_dir" 2>&1 | tee -a "$log"
"$build_dir/sim" 2>&1 | tee -a "$log"
run_dir=$(sed -n 's/^Creating run directory //p' "$log" | tail -n 1)
if [[ -d "$run_dir" ]]; then
    mv -- "$log" "$run_dir/sim.log"
fi
