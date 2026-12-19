#!/bin/bash
# sod_mcstat.sh — MC thermodynamic integration and CE finite-size heat-capacity peaks.
#
# Run from nXX/ (where the MCT_*K/ directories reside).
# Reads E_ave from each MCT_TTTK/CPMEx/ENSEMBLE + MCT_TTTK/CPMEx/ENERGIES and
# performs Gibbs-Helmholtz thermodynamic integration with the T=∞ reference
# S(∞) = kB ln(C(npos,lev)).  The CPMEx variant is read from ../cpme.model when
# present, otherwise infer the sole variant from OUTMC.
#
# Output: thermodynamics.dat and thermodynamics_cpme.dat for CPME, thermodynamics_ce.dat for a CE temperature
# ladder or thermodynamics_ce_lambda.dat for a CE coupling ladder.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PATH="${SCRIPT_DIR}:${PATH}"
. "${SCRIPT_DIR}/sod_common.sh"

sod_show_help "$@" <<'HELP' && exit 0
Usage: sod_mcstat.sh [-hamiltonian CE|CE_LAMBDA|CPME | -critical]

Run from a composition directory nXX/ or one of its subdirectories. Reads
../TEMPERATURES and MCT_*K/ sampling results. Writes thermodynamics tables
for the selected Hamiltonian or heat-capacity peaks for a CE critical scan.
HELP


mode=''
if [[ $# -eq 1 && "$1" == -critical ]]; then
  mode=CE_CRITICAL
elif [[ $# -eq 2 && "$1" == -hamiltonian ]]; then
  case "$2" in
    [Cc][Ee]) mode=CE ;;
    [Cc][Ee]_[Ll][Aa][Mm][Bb][Dd][Aa]) mode=CE_LAMBDA ;;
    [Cc][Pp][Mm][Ee]) mode=CPME ;;
    *) sod_unexpected_arguments; exit 1 ;;
  esac
else
  sod_require_no_arguments "$@" || exit 1
fi

SODPROJECT="$(sod_require_project_root "$PWD")" || exit 1
LEVEL_NAME="$(sod_find_enclosing_level_name "$SODPROJECT" "$PWD" || true)"
if [ -z "$LEVEL_NAME" ]; then
  echo "Error: run sod_mcstat.sh from an nXX/ folder or one of its subfolders."
  exit 1
fi
cd "$SODPROJECT/$LEVEL_NAME" || exit 1

if [ ! -f ../TEMPERATURES ]; then
  echo "Error: required file '../TEMPERATURES' not found."
  echo "Run sod_mcstat.sh from nXX/ or one of its subfolders."
  exit 1
fi

if ! ls -d MCT_*K/ 2>/dev/null | grep -q .; then
  echo "Error: no MCT_*K/ directories found. Run sod_mc.sh first."
  exit 1
fi

if [[ "$mode" == CPME ]]; then
  exec mcstatsod
elif [[ -n "$mode" ]]; then
  exec mcstatsod "$mode"
fi

ce=0
coupling=0
cpme=0
compgen -G 'MCT_*K/CE/' >/dev/null && ce=1
compgen -G 'MCT_*K/CE_lambda/' >/dev/null && coupling=1
compgen -G 'MCT_*K/CPME[01h]/' >/dev/null && cpme=1
if (( coupling && (ce || cpme) )); then
  echo 'Error: CE coupling and temperature-ladder outputs found. Choose -hamiltonian CE_LAMBDA, CE or CPME.' >&2
  exit 1
fi
if [[ $ce == 1 && $cpme == 1 ]]; then
  echo 'Error: both CE and CPME outputs found. Choose -hamiltonian CE or -hamiltonian CPME.' >&2
  exit 1
fi
if [[ $ce == 1 ]]; then
  exec mcstatsod CE
fi
if [[ $coupling == 1 ]]; then
  exec mcstatsod CE_LAMBDA
fi
if [[ $cpme == 0 ]] && compgen -G 'MCT_*K/CE_cells/' >/dev/null; then
  echo 'Error: finite-size CE outputs found. Use sod_mcstat.sh -critical.' >&2
  exit 1
fi
exec mcstatsod
