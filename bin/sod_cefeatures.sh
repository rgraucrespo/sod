#!/bin/bash
# Compiled batch feature driver for pysod.cefit. Run from SODPROJECT.
set -eu
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ ! -x "$script_dir/cefeatures" ]]; then
    echo "Error: cefeatures is missing. Build SOD with make." >&2
    exit 1
fi
exec "$script_dir/cefeatures" "$@"
