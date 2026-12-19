#!/bin/bash
# This script generates the calculation input files (eg for VASP) from INSOD and ENSEMBLE

# Resolve script directory and find executables
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PATH="${SCRIPT_DIR}:${PATH}"
. "${SCRIPT_DIR}/sod_common.sh"

sod_show_help "$@" <<'HELP' && exit 0
Usage: sod_gener.sh [-first N | -choose INDEX ... | -choose SELECTOR [N]]

Run from SODPROJECT or from a composition or sample directory with ENSEMBLE.
Reads INSOD, SGO, ENSEMBLE and the template required by the calculator.
Writes cYY/ calculator inputs and, for an external calculator, job_sender.

Selectors are bestSQS, lowestENERGY, highestENERGY and random. By default a
selector picks one configuration. With no option, generate the whole ensemble.
HELP


sod_validate_generation_args "$@" || exit 1

SODPROJECT="$(sod_require_project_root "$PWD")" || exit 1
LAUNCH_DIR="$(cd "$PWD" && pwd -P)"
LEVEL_NAME="$(sod_find_enclosing_level_name "$SODPROJECT" "$LAUNCH_DIR" || true)"
cd "$SODPROJECT" || exit 1
ENSEMBLE_SUBDIR=""
if [ -n "$LEVEL_NAME" ] && [ -f "$LAUNCH_DIR/ENSEMBLE" ]; then
  ENSEMBLE_SUBDIR="${LAUNCH_DIR#$SODPROJECT/}"
fi
# Symmetry repair can also change the project-level supercell shared by levels.
sod_record_energy_inputs "$SODPROJECT" "$SODPROJECT"/n[0-9]*/ "$LAUNCH_DIR" || exit 1
sod_ensure_symmetry "$SODPROJECT" || exit 1

FILER=$(sod_read_insod_filer INSOD) || exit 1
sod_generate_inputs "$FILER" "$ENSEMBLE_SUBDIR" "$@"
