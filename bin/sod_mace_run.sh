#!/bin/bash
# sod_mace_run.sh — MACE machine-learning-potential energies and relaxation.
#
# Wrapper around pysod.cli.mace_run. Like the other post-processing scripts it
# runs from SODPROJECT/ (every nXX/) or from SODPROJECT/nXX/ (that level only),
# and it reads options from a mace_run_settings.yaml file when one is present
# (nXX/ takes priority over SODPROJECT). Anything given on the command line
# overrides the file.
#
# The Python stack (torch, ase, mace-torch, nvalchemi-toolkit) is optional and
# is not installed by 'make'. Set SOD_PYTHON to the interpreter that has it:
#
#   export SOD_PYTHON=~/miniconda3/envs/nvalchemi/bin/python
#
# See pysod/README.md and docs/mace.rst.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "${SCRIPT_DIR}/sod_common.sh"

PY="${SOD_PYTHON:-python3}"
if [[ $# -eq 1 && ( "$1" == -h || "$1" == --help ) ]]; then
    if ! command -v "$PY" >/dev/null 2>&1; then
        echo "Error: python interpreter not found: $PY. Set SOD_PYTHON to a Python 3 interpreter." >&2
        exit 1
    fi
    sod_locate_pysod "$PY" "$SCRIPT_DIR" || exit 1
    exec "$PY" -m pysod.cli.mace_run "$@"
fi

# Fail early with the standard message if we are not inside a SODPROJECT; the
# Python tool checks this too, but this keeps the error identical to the other
# wrappers and avoids paying interpreter start-up to learn it.
sod_require_project_root "$PWD" >/dev/null || exit 1

if ! command -v "$PY" >/dev/null 2>&1; then
    echo "Error: python interpreter not found: $PY" >&2
    echo "       Set SOD_PYTHON to an interpreter with the MACE stack installed," >&2
    echo "       for example: export SOD_PYTHON=~/miniconda3/envs/nvalchemi/bin/python" >&2
    exit 1
fi
if ! "$PY" -c 'import torch, ase, mace, nvalchemi' >/dev/null 2>&1; then
    echo "Error: the MACE stack is not available in $PY." >&2
    echo "       Needs torch, ase, mace-torch and nvalchemi-toolkit." >&2
    echo "       Set SOD_PYTHON to the right interpreter, or see pysod/README.md" >&2
    echo "       for installation instructions." >&2
    exit 1
fi

sod_locate_pysod "$PY" "$SCRIPT_DIR" || exit 1

exec "$PY" -m pysod.cli.mace_run "$@"
