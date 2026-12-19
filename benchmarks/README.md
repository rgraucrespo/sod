# benchmarks

Development tooling for measuring MACE and Monte Carlo performance. Nothing here is needed
to build or run SOD, and nothing in `pysod/` imports it — benchmark-only options
are deliberately kept out of the CLI so they never become user surface.

| File | Role |
|---|---|
| `bench_sod_mace.py` | Times single-point and relaxation throughput; writes JSON |
| `plot_throughput.py` | Renders `docs/_static/mace_throughput.svg` from that JSON |
| `plot_batching.py` | Renders `docs/_static/mace_batching.svg` from that JSON |
| `bench_ce_kernel.sh` | Times the CE swap kernel or the perovskite wrapper |
| `results/` | Committed JSON from the runs behind the numbers in `docs/mace.rst` |

![Batch size buys speed with diminishing returns, at a memory cost that stays
linear. Three panels against batch size for 710 configurations of 64 atoms:
(a) relaxation speedup over batch 1, reaching 7.9x with fixed batches and 9.2x
with refill; (b) wall-clock time to process the level; (c) peak GPU memory
against a 16 GiB card limit.](../docs/_static/mace_batching.svg)

## Running

Needs a CUDA GPU and the MLIP stack (see `pysod/README.md`):

```bash
~/miniconda3/envs/nvalchemi/bin/python benchmarks/bench_sod_mace.py
~/miniconda3/envs/nvalchemi/bin/python benchmarks/plot_batching.py
~/miniconda3/envs/nvalchemi/bin/python benchmarks/plot_throughput.py
```

Both plot scripts default to the 710-configuration run,
`results/sod_mace_benchmark_710.json`, which is the dataset behind the
Performance section of `docs/mace.rst`, so the commands above redraw the
committed figures as they stand. The earlier 71-configuration run is kept as
`results/sod_mace_benchmark.json` and can be plotted with `-data`.

`bench_sod_mace.py` measures `example01/FILER0_mace/n04`, 64 atoms per
configuration, MACE `medium-0b2`, float32. A full run takes roughly ten
minutes. `-level`, `-model` and `-repeats` change the workload;
`-skip-relax` / `-skip-single-point` run half of it.

## Methodology

Getting these numbers to mean what they appear to mean needs four things, all
handled by the script:

- Model loading and any foundation-model download are outside every timer.
- Every point is warmed up over the same batch shape **and** the first timed
  repeat is discarded. Ragged-shape setup and kernel autotuning otherwise
  dominate the first run — before this, the spread across repeats was as much
  as 8 s on a 2 s measurement; after it, under 0.4 s.
- `torch.cuda.synchronize` brackets every timer, so the numbers are not just
  kernel-launch latency.
- The reported value is the best of the remaining repeats, the convention the
  original prototype benchmarks used.

Peak memory is measured in a separate pass after `reset_peak_memory_stats`, and
it is the reason the e3nn curve stops where it does: past batch 16 e3nn exceeds
a 16 GiB card, so its timings there measure thrashing rather than throughput and
the plot omits them.

## Regenerating the figures after a change

Both plot scripts read everything they draw — batch sizes, memory ceilings,
GPU name, repeat count — from the JSON, so re-running them is enough; the
captions and the memory annotation follow the data. If you re-run on a
different GPU, update the prose in `docs/mace.rst` too, which quotes specific
numbers.

### CPME Monte Carlo baseline

Run `benchmarks/bench_cpme_mc.sh` after building SOD. It times the complete
example15 wrapper at 300 K (2,400 equilibration and 24,000 production steps)
in a temporary project. With gfortran 13.3 on a Ryzen 7 9700X one run took 0.54 s
with the original unoptimised build and 0.32 s at `-O2`. These wall times
include loading the model, symmetry reduction and writing the ensemble.

Run `benchmarks/bench_ce_kernel.sh` to time the binary CE sampler separately.
It builds with gfortran `-O3 -march=native` in a temporary directory and times
two million trial swaps (rounded down to whole sweeps) at half occupancy on
a simple cubic lattice with six nearest neighbours. Setup and ten warm-up
sweeps are outside the timer. With the same compiler and CPU as above, one
run gave 14.8, 12.4, 12.1 and 9.8 million trials/s at L = 8, 12, 16 and 24.

### Perovskite CE Monte Carlo

Build SOD with `make`. The benchmark defaults to a MAPb(I,Br)₃ fixture with
rounded pair and triplet ECIs and zero constant and point terms. An
optional path supplies a specific model.

```sh
benchmarks/bench_ce_kernel.sh --perovskite
benchmarks/bench_ce_kernel.sh --perovskite /path/to/ce.model
```

The benchmark runs `sod_mc.sh` in a temporary copy of the example18 inputs
at 350 K and x = 0.5 in a 12³ repeat with 5184 active sites. Each run has
300 equilibration and 800 production sweeps. Wall time includes setup and
output. The script takes the median of three runs after an untimed warm-up
run. The default sampler measures fitted orbit correlations. The two
probe cases add `observe_cutoffs 7.0` and `environment Pb 3.5` with the
indicated `n_meas` stride.

Use `SOD_BENCH_BIN=/path/to/bin` to compare builds with the same script and
model. On Linux, use `taskset` to keep both builds on the same CPU. The
following results used the fitted model (CRC64 `9433195D43C8CADC`), gfortran
13.3 and SOD's default `-O2` build on one Ryzen 7 9700X core. They compare
commit `4fb7df23` with the partner-list kernel.

| Case | Before (million trial swaps/s) | After (million trial swaps/s) |
|---|---:|---:|
| Default | 6.00 | 13.26 |
| Probe and extra pairs, stride 10 | 6.03 | 13.11 |
| Probe and extra pairs, stride 1 | 5.39 | 10.54 |

With the fitted model, both kernels ran 16 temperatures uniformly spaced in
inverse temperature down to 350 K, with 2000 equilibration and 2000 production
sweeps per temperature. The SRO free energy was −0.92534 ± 0.00105 meV per
parent cell before the change and −0.92389 ± 0.00106 meV after it. In separate
350 K runs with eight seeds per build, all three Warren–Cowley estimates and
all seven Pb environment fractions differed by at most 1.7 combined standard
errors.

On the same CPU and compiler, batching random draws increased throughput
from 13.05 to 14.51 million trial swaps/s in the default case, from 13.17
to 14.26 at probe stride 10, and from 10.33 to 11.12 at stride 1. These
measurements compare `f829c9efc` with the batched sampler using the same
fitted model. The batches preserve the order of the two proposal draws and
the uphill acceptance draw, including the RNG state at the end of a sweep.
