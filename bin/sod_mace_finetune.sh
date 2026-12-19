#!/bin/bash
# sod_mace_finetune.sh — fine-tune MACE on the DFT you calculated for a SOD study.
#
# Wrapper around pysod.cli.mace_finetune. Like the other post-processing scripts
# it runs from SODPROJECT/ (every nXX/) or from SODPROJECT/nXX/ (that level
# only), and it reads options from a mace_finetune_settings.yaml file when one is
# present. Anything given on the command line overrides the file.
#
#   sod_mace_finetune.sh scan                  what DFT reference data is here
#   sod_mace_finetune.sh crossval -folds 5     honest held-out accuracy
#   sod_mace_finetune.sh train                 the model you deploy
#   sod_mace_run.sh -checkpoint finetune/mace_finetuned.model -relax
#
# 'scan' needs only numpy, torch, ase and mace-torch. Training and scoring also
# need nvalchemi-toolkit, like sod_mace_run.sh. Set SOD_PYTHON to the
# interpreter that has the stack:
#
#   export SOD_PYTHON=~/miniconda3/envs/nvalchemi/bin/python
#
# See pysod/README.md and docs/finetune.rst.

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
    echo "       Needs numpy, torch, ase and mace-torch." >&2
    echo "       Set SOD_PYTHON to the right interpreter, or see pysod/README.md" >&2
    echo "       for installation instructions." >&2
    exit 1
fi
# Training and scoring need nvalchemi-toolkit as well; 'scan' does not, so the
# check is on the command rather than on every invocation.
case "${1:-}" in
    scan|-h|--help|"") ;;
    *)
        if ! "$PY" -c 'import nvalchemi' >/dev/null 2>&1; then
            echo "Error: nvalchemi-toolkit is not available in $PY." >&2
            echo "       'sod_mace_finetune.sh scan' works without it; training and" >&2
            echo "       scoring do not. See pysod/README.md for the full stack." >&2
            exit 1
        fi
        ;;
esac

sod_locate_pysod "$PY" "$SCRIPT_DIR" || exit 1

exec "$PY" -m pysod.cli.mace_finetune "$@"
