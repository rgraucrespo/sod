#!/bin/bash
# Inspect, cross-validate and fit a cluster expansion to native SOD energies.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "${SCRIPT_DIR}/sod_common.sh"

PY="${SOD_PYTHON:-python3}"
if ! command -v "$PY" >/dev/null 2>&1; then
    echo "Error: Python interpreter not found: $PY. Set SOD_PYTHON." >&2
    exit 1
fi
sod_locate_pysod "$PY" "$SCRIPT_DIR" || exit 1
exec "$PY" -m pysod.cli.cefit "$@"
