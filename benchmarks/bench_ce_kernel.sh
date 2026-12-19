#!/usr/bin/env bash
set -eu
root=$(cd "$(dirname "$0")/.." && pwd)
if [ "${1:-}" = --perovskite ]; then
    if [ "$#" -gt 2 ]; then
        echo 'Usage: benchmarks/bench_ce_kernel.sh --perovskite [MODEL]' >&2
        exit 1
    fi
    model=${2:-$root/benchmarks/fixtures/perovskite_pair_triplet.model}
    if [ ! -f "$model" ]; then
        printf 'Model file not found: %s\n' "$model" >&2
        exit 1
    fi
    bin=$(cd "${SOD_BENCH_BIN:-$root/bin}" && pwd)
    if [ ! -x "$bin/mcsod" ]; then
        echo 'Build SOD with make before running the perovskite benchmark.' >&2
        exit 1
    fi
    project=$(mktemp -d)
    trap 'rm -rf "$project"' EXIT
    cp "$root/examples/example18/INSOD" "$root/examples/example18/SGO" "$project/"
    cp -- "$model" "$project/ce.model"
    cd "$project"
    export LC_ALL=C TERM=dumb
    TIMEFORMAT=%R
    equil=300
    production=800
    printf '350\n' > TEMPERATURES
    printf 'Case                     Median wall (s)   Trial swaps/s\n'
    for mode in default probe_stride10 probe_stride1; do
        printf '%s\n' 0 "$production" random 0 "$equil" 0 4242 'hamiltonian CE' 'mc_cell 12 12 12' > INMC
        case "$mode" in
            probe_stride10) printf '%s\n' 'observe_cutoffs 7.0' 'environment Pb 3.5' 'n_meas 10' >> INMC ;;
            probe_stride1) printf '%s\n' 'observe_cutoffs 7.0' 'environment Pb 3.5' 'n_meas 1' >> INMC ;;
        esac
        : > timings
        for run in 0 1 2 3; do
            { time "$bin/sod_mc.sh" > run.log 2>&1; } 2> elapsed || { cat run.log >&2; exit 1; }
            if [ "$run" -ne 0 ]; then cat elapsed >> timings; fi
        done
        summary=n096/MCT_350K/CE/OUTMC
        trials=$(awk '$1 == "trials" {print $2}' "$summary")
        sites=$(awk '$1 == "active_sites" {print $2}' "$summary")
        substitutions=$(awk '$1 == "substitutions" {print $2}' "$summary")
        if [ "$sites" != 5184 ] || [ "$substitutions" != 2592 ] || [ "$trials" != "$((sites * production))" ]; then
            echo 'Unexpected trial count for the perovskite benchmark.' >&2
            exit 1
        fi
        median=$(sort -n timings | sed -n '2p')
        awk -v mode="$mode" -v elapsed="$median" -v trials="$((sites * (equil + production)))" \
            'BEGIN {printf "%-24s %14.3f %15.0f\n", mode, elapsed, trials/elapsed}'
    done
    awk '$1 == "model_crc64" {print "Model CRC64:", $2}' "$summary"
    exit
fi
if [ "$#" -ne 0 ]; then
    echo 'Usage: benchmarks/bench_ce_kernel.sh [--perovskite [MODEL]]' >&2
    exit 1
fi
build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT
cd "$build"
gfortran -O3 -march=native "$root/src/spin_observables.f90" "$root/src/cemod.f90" \
    "$root/src/insod_reader.f90" "$root/src/config_sampling.f90" "$root/src/cell.f90" \
    "$root/src/ce_orbits.f90" "$root/src/ce_correlations.f90" "$root/src/mc_engine.f90" \
    "$root/benchmarks/bench_ce_kernel.f90" -o bench
./bench
