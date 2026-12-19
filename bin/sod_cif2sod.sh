#!/bin/bash
# sod_cif2sod.sh — a CIF with substitutional disorder into INSOD and SGO.
#
# Wrapper around pysod.cli.cif2sod. Reads a CIF whose disorder is written the
# ordinary way — two atom sites at one position with fractional occupancies, or
# a single site with occupancy below one — and writes the two files a SOD
# project starts from:
#
#   sod_cif2sod.sh disordered.cif -supercell 2 2 2
#   sod_comb.sh                                     # enumerate
#
# The supercell is yours to choose. What the tool works out is the number of
# target sites the symmetry generates in it, and hence the substitution count
# that reproduces the CIF's composition. When the supercell cannot express that
# composition it stops and names supercells that can; -nearestx accepts the
# nearest count instead.
#
#   sod_cif2sod.sh x.cif -supercell 2 2 2 -out SODPROJECT -filer 0
#   sod_cif2sod.sh x.cif -supercell 3 1 1 -nearestx
#   sod_cif2sod.sh x.cif -supercell 2 2 2 -substitute vacancy
#   sod_cif2sod.sh -h
#
# Binary disorder on one sublattice only: A/B, or A/vacancy. Multi-target,
# multi-nary and molecular substitutions are all expressible in INSOD and are
# written by hand; see README.md.
#
# Unlike the sod_mace_*.sh tools this one needs no machine-learning stack: it is
# text in, text out, and runs under any Python 3. SOD_PYTHON is honoured if set.
#
# Unlike the post-processing scripts it does not run inside a SODPROJECT — it
# creates one, so it runs anywhere and writes where -out says.
#
# See docs/cif2sod.rst.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "${SCRIPT_DIR}/sod_common.sh"

PY="${SOD_PYTHON:-python3}"
if ! command -v "$PY" >/dev/null 2>&1; then
    echo "Error: python interpreter not found: $PY" >&2
    echo "       This tool needs only a standard Python 3; set SOD_PYTHON if" >&2
    echo "       python3 is not on your PATH." >&2
    exit 1
fi

sod_locate_pysod "$PY" "$SCRIPT_DIR" || exit 1

exec "$PY" -m pysod.cli.cif2sod "$@"
