#!/bin/bash
# Run grand-canonical statistics from a directory containing INGC alongside
# the project's composition levels.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PATH="${SCRIPT_DIR}:${PATH}"
. "${SCRIPT_DIR}/sod_common.sh"

sod_show_help "$@" <<'HELP' && exit 0
Usage: sod_gcstat.sh

Run from the analysis directory containing INGC alongside the nXX/ levels.
Reads the levels' ENSEMBLE and ENERGIES, optional DATA and spectra files, and
the analysis directory's optional TEMPERATURES. Writes probabilities.dat,
thermodynamics.dat and any requested averages after a successful solve.
HELP
sod_require_no_arguments "$@" || exit 1


SODPROJECT="$(sod_require_project_root "$PWD")" || exit 1
XDIR="$(sod_find_ancestor_with_file "$SODPROJECT" "$PWD" INGC)" || {
    echo "Error: INGC not found in the current folder or its parents below SODPROJECT/." >&2
    exit 1
}

# Stage beside the results so each finished output can be renamed in place.
work=$(mktemp -d "$XDIR/.sod-gcstat.XXXXXX") || exit 1
publish_lock=''
cleanup() {
    rm -rf -- "$work"
    if [ -n "$publish_lock" ]; then
        rmdir -- "$publish_lock"
    fi
}
trap cleanup EXIT
trap 'exit 129' HUP
trap 'exit 130' INT
trap 'exit 143' TERM

cp -- "$XDIR/INGC" "$work/INGC" || exit 1
for name in TEMPERATURES XSPEC; do
    if [ -f "$XDIR/$name" ]; then
        cp -- "$XDIR/$name" "$work/$name" || exit 1
    fi
done

read -r first last surplus < <(sed -n '2p' "$work/INGC")
# The compiled reader uses two-digit filenames for the staged levels.
if [[ ! "$first" =~ ^0*[0-9]{1,2}$ || ! "$last" =~ ^0*[0-9]{1,2}$ ]] ||
   (( 10#$first > 10#$last )); then
    echo "Error: line 2 of $XDIR/INGC must give an ascending substitution range within 0 to 99." >&2
    exit 1
fi

for ((i=10#$first; i<=10#$last; i++)); do
    ndir="$(sod_level_dir_by_number "$SODPROJECT" "$i")" || {
        echo "Error: level directory for nsubs=$i not found in SODPROJECT/." >&2
        exit 1
    }
    level="$SODPROJECT/$ndir"
    sod_check_energy_inputs "$SODPROJECT" "$level" || exit 1
    printf -v tag '%02d' "$i"
    for name in ENSEMBLE ENERGIES; do
        if [ ! -f "$level/$name" ]; then
            echo "Error: required input $level/$name is missing." >&2
            exit 1
        fi
        cp -- "$level/$name" "$work/${name}_$tag" || exit 1
    done
    for name in DATA SPECTRA; do
        if [ -f "$level/$name" ]; then
            cp -- "$level/$name" "$work/${name}_$tag" || exit 1
        fi
    done
    # An explicit local grid takes precedence, otherwise use the first level
    # that provides one, matching the existing input convention.
    if [ ! -f "$work/XSPEC" ] && [ -f "$level/XSPEC" ]; then
        cp -- "$level/XSPEC" "$work/XSPEC" || exit 1
    fi
done

(cd "$work" && gcstatsod) || exit "$?"

for name in thermodynamics.dat probabilities.dat; do
    if [ ! -s "$work/$name" ]; then
        echo "Error: grand-canonical analysis did not produce $name." >&2
        exit 1
    fi
done

# Serialize publication when independent calculations finish together.
if ! mkdir -- "$XDIR/.sod-gcstat-publish"; then
    echo "Error: could not reserve $XDIR for publishing grand-canonical results." >&2
    exit 1
fi
publish_lock="$XDIR/.sod-gcstat-publish"
outputs=(thermodynamics.dat probabilities.dat ave_data.dat ave_spectra.dat)
for name in "${outputs[@]}"; do
    if [ -f "$work/$name" ] && [ -d "$XDIR/$name" ]; then
        echo "Error: cannot publish $name because $XDIR/$name is a directory." >&2
        exit 1
    fi
done
for name in "${outputs[@]}"; do
    if [ -f "$work/$name" ]; then
        mv -f -- "$work/$name" "$XDIR/$name" || exit 1
    elif [ -f "$XDIR/$name" ]; then
        echo "Note: this run did not calculate $name. The existing file is from an earlier run." >&2
    fi
done
