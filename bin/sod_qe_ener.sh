#!/bin/bash

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "${SCRIPT_DIR}/sod_common.sh"

extract_energy() {
  local cdir="$1"
  awk '
    $1 == "!" && $2 == "total" { energy = $5 }
    END {
      if (energy ~ /^[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eEdD][+-]?[0-9]+)?$/) {
        gsub(/[dD]/, "E", energy)
        printf "%.8f\n", energy * 13.6056980659
      }
    }
  ' "${cdir}pw.out"
}

sod_collect_energies pw.out extract_energy
