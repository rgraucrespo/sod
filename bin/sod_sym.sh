#!/bin/bash
# Analyse the INSOD/SGO symmetry without enumerating configurations.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "${SCRIPT_DIR}/sod_common.sh"

sod_show_help "$@" <<'HELP' && exit 0
Usage: sod_sym.sh

Run from a project containing INSOD and SGO. Writes OUTSYM with the number
of inequivalent configurations, plus EQMATRIX, OPERATORS and supercell.cif.
Use sod_comb.sh to enumerate the configurations.
HELP
sod_require_no_arguments "$@" || exit 1


SODPROJECT="$(sod_require_project_root "$PWD")" || exit 1
cd "$SODPROJECT" || exit 1
"${SCRIPT_DIR}/symsod"
