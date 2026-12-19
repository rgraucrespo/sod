#!/bin/bash

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "${SCRIPT_DIR}/sod_common.sh"

extract_energy() {
  local cdir="$1"
  awk '
    $1 == "Final" && $2 == "energy" {
      value = $4
      pv = 0.0
    }
    $1 == "Final" && $2 == "enthalpy" {
      value = $4
      pv = 0.0
    }
    $1 == "Pressure*volume" {
      pv = $3
    }
    END {
      number = "^[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eEdD][+-]?[0-9]+)?$"
      if (value ~ number && pv ~ number) {
        gsub(/[dD]/, "E", value)
        gsub(/[dD]/, "E", pv)
        printf "%.10f\n", value - pv
      }
    }
  ' "${cdir}output.gout"
}

sod_collect_energies output.gout extract_energy
