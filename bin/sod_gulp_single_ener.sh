#!/bin/bash

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "${SCRIPT_DIR}/sod_common.sh"

extract_energy() {
  local cdir="$1"
  awk '($1=="Total") && ($3=="energy") && ($6=="eV") {energy = $5} END {if (energy != "") print energy}' "${cdir}output.gout"
}

sod_collect_energies output.gout extract_energy
