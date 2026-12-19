#!/bin/bash
# Recompute pair means from one saved CPME Metropolis ensemble.
set -eu
script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$script_dir/sod_common.sh"
if [[ $# != 2 ]]; then
    echo 'Usage: sod_mcobs.sh temperature_K pair_cutoff_A (from nXX/MCT_TTTK/CPMEx/)' >&2
    exit 1
fi
sample=$(pwd -P)
project=$(sod_require_project_root "$sample")
relative=${sample#"$project"/}
if [[ ! $relative =~ ^n[0-9]+/MCT_[0-9]+K/CPME[01h]$ ]]; then
    echo 'Run sod_mcobs.sh from a concrete nXX/MCT_TTTK/CPMEx/ sample directory.' >&2
    exit 1
fi
cd "$project"
exec "$script_dir/mcobssod" "$relative" "$@"
