#!/bin/bash
# sod_atomdata2peaks.sh — per-atom values into the peak list sod_p2s.sh broadens.
#
# Wrapper around pysod.cli.atomdata2peaks. It reads a two-column
# nXX/cYY/ATOMDATA_PRED (or ATOMDATA) from every configuration of a level and
# writes the level's PEAKS: one line per configuration, one number per peak, in
# cYY order. That is the file peaks2spec expects, so the rest of the existing
# chain is unchanged:
#
#   sod_mace_trainlocal.sh train ...   # writes cYY/ATOMDATA_PRED everywhere
#   sod_atomdata2peaks.sh              # writes nXX/PEAKS
#   sod_p2s.sh                         # in each nXX/, writes SPECTRA and XSPEC
#   sod_stat.sh                        # averages them into ave_spectra.dat
#
# Like the other post-processing scripts it runs from SODPROJECT/ (every nXX/)
# or from SODPROJECT/nXX/ (that level only).
#
#   sod_atomdata2peaks.sh                    # ATOMDATA_PRED -> PEAKS
#   sod_atomdata2peaks.sh -file ATOMDATA     # the DFT labels instead
#   sod_atomdata2peaks.sh -level n04 -force
#
# PEAKS rows are positional, so this refuses to write a level whose coverage is
# incomplete rather than emit rows that line up with the wrong configurations.
#
# Unlike the sod_mace_*.sh tools this one needs no machine-learning stack: it is
# text in, text out, and runs under any Python 3. SOD_PYTHON is honoured if set.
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
    echo "       This tool needs only a standard Python 3; set SOD_PYTHON if" >&2
    echo "       python3 is not on your PATH." >&2
    exit 1
fi

sod_locate_pysod "$PY" "$SCRIPT_DIR" || exit 1

exec "$PY" -m pysod.cli.atomdata2peaks "$@"
