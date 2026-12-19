#!/bin/bash
# This script generates the correct names for the input files
# It also generates a script that can be used to run all the simulations

# Resolve script directory and find executables
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PATH="${SCRIPT_DIR}:${PATH}"
. "${SCRIPT_DIR}/sod_common.sh"

sod_show_help "$@" <<'HELP' && exit 0
Usage: sod_comb.sh [-eqmatrix-only]

Run from a project containing INSOD and SGO. Reads the calculator template
when required by FILER. Writes OUTSYM, EQMATRIX, supercell.cif and the
nXX/ENSEMBLE files, then generates the requested calculator inputs.
-eqmatrix-only runs the symmetry step. See sod_sym.sh.
HELP


# Keep the former symmetry-only entry point as an alias for sod_sym.sh.
EQMATRIX_ONLY=false
while [ $# -gt 0 ]; do
  case "$1" in
    -eqmatrix-only)
      EQMATRIX_ONLY=true; shift ;;
    *)
      echo "Error: unrecognised argument to sod_comb.sh: $1"
      echo "Usage: sod_comb.sh [-eqmatrix-only]"
      exit 1 ;;
  esac
done

SODPROJECT="$(sod_require_project_root "$PWD")" || exit 1
cd "$SODPROJECT" || exit 1

if ! $EQMATRIX_ONLY; then
  sod_record_energy_inputs "$SODPROJECT" "$SODPROJECT"/n[0-9]*/ || exit 1
fi

"${SCRIPT_DIR}/sod_sym.sh" || { echo "Error: symsod failed"; exit 1; }

if $EQMATRIX_ONLY; then
  exit 0
fi

rm -f ENSEMBLE cSGO

clear

combsod || { echo "Error: combsod failed"; exit 1; }

# Enumeration-only projects do not need the generator.
FILER=$(sod_read_insod_filer INSOD) || exit 1
if [ "$FILER" != -1 ]; then
  sod_generate_inputs "$FILER" ""
fi
