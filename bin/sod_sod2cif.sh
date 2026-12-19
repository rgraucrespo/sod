#!/bin/bash
# sod_sod2cif.sh — the finite-temperature average structure of an ensemble, as a CIF.
#
# Wrapper around pysod.cli.sod2cif. Averages the site occupancies over the full
# configurational space at a temperature statsod has already evaluated, and
# writes the result as a CIF with fractional occupancies in the symmetry of the
# parent structure — the object to compare with a diffraction refinement.
#
#   sod_stat.sh                             # first: statsod writes probabilities.dat
#   sod_sod2cif.sh -temperature 300         # then: the average structure at 300 K
#
# Run from SODPROJECT/ it does every nXX/ that has a probabilities.dat; run from
# nXX/ it does that level. Temperatures come from probabilities.dat, so they are
# the ones in TEMPERATURES; 'inf' asks for the infinite-temperature limit. With
# no -temperature it writes one CIF per block in the file.
#
#   sod_sod2cif.sh                          # every level, every temperature
#   sod_sod2cif.sh -temperature 300 1000 inf
#   sod_sod2cif.sh -level n04 -temperature 300 -o average.cif
#   sod_sod2cif.sh -h
#
# The output is a one-body average: per crystallographic orbit, the averaged
# occupancy of each species. It does not encode short-range order, and it is
# only more informative than the composition when substituents can partition
# between two or more orbits — a spinel's tetrahedral and octahedral sites, say,
# or two substitution targets. The tool says which case yours is.
#
# Version 1 averages occupancies over the parent geometry. Averaging relaxed
# cells and coordinates is not implemented.
#
# Unlike the sod_mace_*.sh tools this one needs no machine-learning stack: it is
# text in, text out, and runs under any Python 3. SOD_PYTHON is honoured if set.
#
# See docs/sod2cif.rst.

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

if [ "$#" -eq 0 ] || { [ "$1" != "-h" ] && [ "$1" != "--help" ]; }; then
    SODPROJECT="$(sod_require_project_root "$PWD")" || exit 1
    sod_ensure_symmetry "$SODPROJECT" || exit 1
fi

exec "$PY" -m pysod.cli.sod2cif "$@"
