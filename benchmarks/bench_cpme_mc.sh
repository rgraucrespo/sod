#!/usr/bin/env bash
# Time the seeded example15 CPME run, including model loading and output.
set -eu
root=$(cd "$(dirname "$0")/.." && pwd)
fixture="$root/examples/example15"
project=$(mktemp -d)
trap 'rm -rf "$project"' EXIT
cd "$project"
cp "$fixture"/{INMC,INSOD,SGO,EQMATRIX,OPERATORS,supercell.cif} .
for level in n00 n01 n02 n03 n12 n21 n22 n23 n24; do
    mkdir "$level"
    cp "$fixture/$level/ENSEMBLE" "$level/"
    if [[ -f "$fixture/$level/ENERGIES" ]]; then
        cp "$fixture/$level/ENERGIES" "$level/"
    fi
done
echo 300 > TEMPERATURES
export TERM=dumb
time "$root/bin/sod_mc.sh" > run.log || { cat run.log >&2; exit 1; }
test -s n12/MCT_300K/CPMEh/OUTMC
