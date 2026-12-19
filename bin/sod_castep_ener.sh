#!/bin/bash

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "${SCRIPT_DIR}/sod_common.sh"

extract_energy() {
  local cdir="$1"
  awk '$1 == "Final" && $2 == "energy," {energy = $(NF-1)} END {if (energy != "") print energy}' "${cdir}castep.castep"
}

sod_collect_energies castep.castep extract_energy
