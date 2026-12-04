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
{
    cmake -S "$project_dir" -B "$build_dir"
    cmake --build "$build_dir"
    "$build_dir/sim" --test
} > "$build_dir/sim_preflight.log" 2>&1
