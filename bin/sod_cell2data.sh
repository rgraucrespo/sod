#!/bin/bash
# sod_cell2data.sh — relaxed cell parameters into the DATA file statsod averages.
#
# Wrapper around pysod.cli.cell2data. The cell extractors write nXX/CELL: one
# row per configuration, in cYY order, holding the parameters the lattice
# system leaves free. statsod averages per-configuration observables over the
# ensemble, but reads them from nXX/DATA, which is the same table with its
# column count on the first line. This is that step:
#
#   sod_mace_run.sh -relax -relaxcell -lattice cub   # writes nXX/CELL
#   sod_vasp_cell.sh cub                             # or from VASP CONTCARs
#   sod_gulp_cell.sh cub                             # or from GULP output
#   sod_cell2data.sh -lattice cub                    # writes nXX/DATA
#   sod_stat.sh                                      # writes nXX/ave_data.dat
#
# Like the other post-processing scripts it runs from SODPROJECT/ (every nXX/)
# or from SODPROJECT/nXX/ (that level only).
#
#   sod_cell2data.sh                         # CELL -> DATA, every level
#   sod_cell2data.sh -lattice cub            # and check the column count
#   sod_cell2data.sh -level n04 -force
#
# DATA rows are positional, so this refuses to write a level whose CELL does
# not cover every configuration of its ENSEMBLE, and refuses to overwrite a
# DATA that differs from what it would write — DATA can hold any observable,
# and the one already there may have nothing to do with the cell.
#
# Unlike the sod_mace_*.sh tools this one needs no machine-learning stack: it is
# text in, text out, and runs under any Python 3. SOD_PYTHON is honoured if set.
#
# See README.md, "Configurational averages and thermodynamics".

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

exec "$PY" -m pysod.cli.cell2data "$@"
