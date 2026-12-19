#!/bin/bash
# sod_vasp_nmr.sh — VASP NMR shieldings into the per-atom ATOMDATA files.
#
# Wrapper around pysod.cli.vasp_nmr. Reads each configuration's OUTCAR from a
# LCHIMAG = .TRUE. calculation and writes cYY/ATOMDATA: one line per atom of the
# chosen element, "index  shift", with shift = reference - sigma_iso in ppm.
#
#   sod_vasp_nmr.sh -show ref_LiCl/OUTCAR          # read sigma for the standard
#   sod_vasp_nmr.sh -element Li -reference 90.9856 # label every configuration
#   sod_vasp_nmr.sh -element Li -reference 90.9856 -level n09 -force
#
# -reference must come from the same PAW datasets, cutoff and LCHIMAG settings as
# the configurations: a chemical shift is a difference of two shieldings and only
# means anything when both were computed the same way.
#
# Atom order is the subtle part and is checked rather than assumed. ATOMDATA
# indices refer to the structure file SOD wrote, while VASP's POSCAR regroups
# atoms by element, so ion N is usually not atom N. Each ion is matched to a
# structure atom by position, and an ambiguous match is an error — a permutation
# of Li atoms among themselves would pass any element-based check and put every
# shift on the wrong atom, leaving a spectrum that still looks right.
#
# Only configurations that have an OUTCAR are written. Sparse labels are the
# premise of sod_mace_trainlocal.sh, which learns the rest.
#
# Like the other post-processing scripts it runs from SODPROJECT/ (every nXX/)
# or from SODPROJECT/nXX/ (that level only).
#
# Needs no machine-learning stack: text in, text out, any Python 3.
# SOD_PYTHON is honoured if set.
#
# See docs/vasp_nmr.rst.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "${SCRIPT_DIR}/sod_common.sh"

# Fail early with the standard message if we are not inside a SODPROJECT; the
# Python tool checks this too, but this keeps the error identical to the other
# wrappers and avoids paying interpreter start-up to learn it.
#
# -show is the exception: it reads one named OUTCAR and prints its shieldings,
# which is how you read the reference compound — and a reference compound is
# calculated outside the project it is the reference for.
needs_project=1
for arg in "$@"; do
    case "$arg" in
        -show|-h|--help) needs_project=0 ;;
    esac
done
if [ "$needs_project" -eq 1 ]; then
    sod_require_project_root "$PWD" >/dev/null || exit 1
fi

PY="${SOD_PYTHON:-python3}"
if ! command -v "$PY" >/dev/null 2>&1; then
    echo "Error: python interpreter not found: $PY" >&2
    echo "       This tool needs only a standard Python 3; set SOD_PYTHON if" >&2
    echo "       python3 is not on your PATH." >&2
    exit 1
fi

sod_locate_pysod "$PY" "$SCRIPT_DIR" || exit 1

exec "$PY" -m pysod.cli.vasp_nmr "$@"
