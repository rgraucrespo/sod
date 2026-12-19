#!/bin/bash
# sod_mace_trainlocal.sh — learn a per-atom property from sparse DFT labels.
#
# Wrapper around pysod.cli.mace_trainlocal. Like the other post-processing
# scripts it runs from SODPROJECT/ (every nXX/) or from SODPROJECT/nXX/ (that
# level only), and reads options from a mace_trainlocal_settings.yaml file in
# SODPROJECT when one is present. Anything given on the command line overrides
# the file.
#
#   sod_mace_trainlocal.sh train   -out runs/sn_shift
#   sod_mace_trainlocal.sh predict -trained runs/sn_shift/model -out runs/sn_pred
#
# The Python stack (torch, ase, mace-torch) is optional and is not installed by
# 'make'. Unlike sod_mace_run.sh this tool does NOT need nvalchemi-toolkit: it uses
# MACE's own calculator to extract frozen descriptors. Set SOD_PYTHON to the
# interpreter that has the stack:
#
#   export SOD_PYTHON=~/miniconda3/envs/nvalchemi/bin/python
#
# See pysod/README.md and docs/trainlocal.rst.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "${SCRIPT_DIR}/sod_common.sh"

# Fail early with the standard message if we are not inside a SODPROJECT; the
# Python tool checks this too, but this keeps the error identical to the other
# wrappers and avoids paying interpreter start-up to learn it.
sod_require_project_root "$PWD" >/dev/null || exit 1

PY="${SOD_PYTHON:-python3}"
if ! command -v "$PY" >/dev/null 2>&1; then
    echo "Error: python interpreter not found: $PY" >&2
    echo "       Set SOD_PYTHON to an interpreter with the MACE stack installed," >&2
    echo "       for example: export SOD_PYTHON=~/miniconda3/envs/nvalchemi/bin/python" >&2
    exit 1
fi
if ! "$PY" -c 'import numpy, torch, ase, mace' >/dev/null 2>&1; then
    echo "Error: the MACE stack is not available in $PY." >&2
    echo "       Needs numpy, torch, ase and mace-torch (nvalchemi is not required)." >&2
    echo "       Set SOD_PYTHON to the right interpreter, or see pysod/README.md" >&2
    echo "       for installation instructions." >&2
    exit 1
fi

sod_locate_pysod "$PY" "$SCRIPT_DIR" || exit 1

exec "$PY" -m pysod.cli.mace_trainlocal "$@"
