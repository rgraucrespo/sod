#!/bin/bash

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "${SCRIPT_DIR}/sod_common.sh"

sod_show_help "$@" <<'HELP' && exit 0
Usage: sod_vasp_ener.sh

Run from SODPROJECT to collect every level or from nXX/ for one level.
Reads OUTCAR in each cYY/ configuration and checks VASP run records when
present. Writes ENERGIES beside the ensemble. Missing results can leave
a sparse table for calibration.
HELP
sod_require_no_arguments "$@" || exit 1


SODPROJECT="$(sod_require_project_root "$PWD")" || exit 1
LEVEL_NAME="$(sod_find_enclosing_level_name "$SODPROJECT" "$PWD" || true)"

extract_energy() {
  local cdir="$1"
  grep sigma "${cdir}OUTCAR" | awk '{print $7}' | tail -1
}

process_level() (
  local energies_file="$1"
  shift
  local cdir config m energy record state crc bytes out_crc out_bytes extra inputs output staged
  local n_missing=0 n_written=0 n_unverified=0
  staged=$(mktemp "$energies_file.XXXXXX") || exit 1
  trap 'rm -f "$staged"' EXIT
  for cdir in "$@"; do
    config=$(basename "$cdir")
    m=$((10#${config#c}))
    if [ -d "${cdir}.sod-vasp-lock" ]; then
      echo "Error: a VASP run is active in $cdir. Collect energies after it finishes." >&2
      exit 1
    fi
    record="${cdir}.sod-vasp-run"
    if [ -f "$record" ]; then
      read -r state crc bytes out_crc out_bytes extra < "$record" || exit 1
      inputs=$(sod_vasp_inputs "$cdir") || inputs=''
      output=''
      if [ -f "${cdir}OUTCAR" ]; then
        output=$(cksum < "${cdir}OUTCAR") || exit 1
      fi
      if [ "$state" != complete ] || [ -z "$output" ] || [ -n "$extra" ] ||
         [ "$inputs" != "$crc $bytes" ] || [ "$output" != "$out_crc $out_bytes" ]; then
        echo "Error: $cdir does not match its VASP run record. Rerun VASP before collecting energies." >&2
        exit 1
      fi
    fi
    energy=''
    if [ -f "${cdir}OUTCAR" ]; then
      energy=$(extract_energy "$cdir")
    fi
    if [ -z "$energy" ]; then
      n_missing=$((n_missing + 1))
      continue
    fi
    if [ -f "$record" ]; then
      printf '# sod-vasp-v1 %d %s %s %s\n' "$m" "$config" "$crc" "$bytes" >> "$staged" || exit 1
    else
      n_unverified=$((n_unverified + 1))
    fi
    printf '%d  %s\n' "$m" "$energy" >> "$staged" || exit 1
    n_written=$((n_written + 1))
  done
  if [ "$n_written" -eq 0 ]; then
    echo "Error: no VASP energies found for $energies_file. Any existing table was preserved." >&2
    exit 1
  fi
  if [ "$n_missing" -gt 0 ]; then
    echo "Warning: missing energies for $n_missing configuration(s)."
  fi
  if [ "$n_unverified" -gt 0 ]; then
    echo "Warning: $n_unverified VASP energy row(s) in $energies_file have no run record." >&2
  fi
  mv -f "$staged" "$energies_file"
)

if [ -z "$LEVEL_NAME" ]; then
  # Called from SODPROJECT/: extract energies for all nXX/ levels
  cd "$SODPROJECT" || exit 1
  if ! ls -d n[0-9]*/ 2>/dev/null | grep -q .; then
    echo "Error: no nXX/ folders found in SODPROJECT/."
    exit 1
  fi
  status=0
  for ndir in n[0-9]*/; do
    cdirs=()
    while IFS= read -r name; do
      cdirs+=("${ndir}${name}/")
    done < <(sod_config_dirs_in_order "$ndir")
    process_level "${ndir}ENERGIES" "${cdirs[@]}" || status=1
  done
  exit "$status"
else
  # Called from nXX/: extract energies for this level only
  cd "$SODPROJECT/$LEVEL_NAME" || exit 1
  if ! ls -d c[0-9]*/ 2>/dev/null | grep -q .; then
    echo "Error: no cYY/ folders found in ${LEVEL_NAME}/."
    exit 1
  fi
  cdirs=()
  while IFS= read -r name; do
    cdirs+=("${name}/")
  done < <(sod_config_dirs_in_order)
  process_level "ENERGIES" "${cdirs[@]}"
fi
