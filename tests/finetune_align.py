"""Energy alignment and rank correlation.

An MLIP's absolute energy zero is arbitrary against a DFT reference, so
predictions are aligned before any energy error is quoted.  Within one nXX the
composition is fixed and the mismatch is a single unobservable constant; across
levels it is one constant per element.  Both must come out of the same least
squares, and the degrees of freedom it consumed must be reported honestly --
that number is what says how much of the agreement was fitted.

Spearman is computed here from numpy rather than scipy, which is not a pysod
dependency, so it is checked against a case with a known answer and against
scipy itself when scipy happens to be installed.
"""
import sys

import numpy as np

sys.path.insert(0, sys.argv[1])
from pysod.mace.finetune import score as S  # noqa: E402


def check(condition, message):
    if not condition:
        raise SystemExit(f"FAIL: {message}")


rng = np.random.default_rng(0)

# ── one composition: the mismatch is a single constant ────────────────────────
counts = [{3: 4, 11: 4, 8: 16}] * 30
true = rng.normal(-500, 2.0, len(counts))
offset = 7.25
pred = true - offset
aligned, info = S.align(pred, true, counts)
check(np.abs(aligned - true).max() < 1e-9,
      f"fixed composition: alignment left {np.abs(aligned - true).max():.2e} eV")
check(info["dof_used"] == 1,
      f"fixed composition should consume 1 d.o.f., not {info['dof_used']}")
check(info["n_structures"] == len(counts), "n_structures misreported")

# The shifts are per atom, so they must reconstruct the constant.
per_atom = info["shift_per_atom_eV"]
recovered = sum(per_atom[z] * n for z, n in counts[0].items())
check(abs(recovered - offset) < 1e-9,
      f"per-atom shifts do not rebuild the offset: {recovered} vs {offset}")

# ── several compositions: one constant per element ────────────────────────────
# Independently varying counts, so all three shifts are separately observable.
shifts = {3: 0.37, 11: -0.62, 8: 0.11}
counts, true = [], []
for n_li in range(0, 9):
    for n_o in (14, 16, 18):
        entry = {3: n_li, 11: 8 - n_li, 8: n_o}
        counts.append(entry)
        true.append(rng.normal(-500 - 3 * n_li - 20 * n_o, 1.0))
true = np.array(true)
pred = true - np.array([sum(shifts[z] * n for z, n in c.items()) for c in counts])
aligned, info = S.align(pred, true, counts)
check(np.abs(aligned - true).max() < 1e-9,
      f"per-element alignment left {np.abs(aligned - true).max():.2e} eV")
check(info["dof_used"] == 3,
      f"three independently varying species should consume 3 d.o.f., "
      f"not {info['dof_used']}")
for z, value in shifts.items():
    check(abs(info["shift_per_atom_eV"][z] - value) < 1e-9,
          f"element {z}: recovered {info['shift_per_atom_eV'][z]}, expected {value}")

# A substitutional SOD series is rank-deficient: Li + Na is fixed by the site
# count, so the three shifts are not separately observable and lstsq returns the
# minimum-norm solution.  Alignment must still be exact -- only the *number* of
# fitted degrees of freedom changes, which is why it is reported.
sod_counts = [{3: n_li, 11: 8 - n_li, 8: 16} for n_li in range(0, 9) for _ in range(4)]
sod_true = rng.normal(-500, 2.0, len(sod_counts))
sod_pred = sod_true - np.array(
    [sum(shifts[z] * n for z, n in c.items()) for c in sod_counts])
sod_aligned, sod_info = S.align(sod_pred, sod_true, sod_counts)
check(np.abs(sod_aligned - sod_true).max() < 1e-9,
      "a fixed-site-count series did not align exactly")
check(sod_info["dof_used"] == 2,
      f"a fixed-site-count series has rank 2, reported {sod_info['dof_used']}")

# Alignment is a shift, not a fit: it cannot manufacture agreement where the
# predictions are simply wrong.
noisy = true - 4.0 + rng.normal(0, 0.5, len(true))
aligned, _ = S.align(noisy, true, counts)
check(np.abs(aligned - true).max() > 0.3,
      "alignment absorbed genuine error, not just the reference offset")
check(abs(np.mean(aligned - true)) < 0.2,
      "alignment did not remove the offset it was there to remove")

# ── rank correlation ──────────────────────────────────────────────────────────
check(abs(S.spearman(np.arange(10.0), np.arange(10.0)) - 1.0) < 1e-12,
      "spearman of a series with itself is not 1")
check(abs(S.spearman(np.arange(10.0), -np.arange(10.0)) + 1.0) < 1e-12,
      "spearman of a reversed series is not -1")
# Monotone but nonlinear: Spearman sees rank, so it stays 1 where Pearson would not.
check(abs(S.spearman(np.arange(1.0, 11.0), np.arange(1.0, 11.0) ** 3) - 1.0) < 1e-12,
      "spearman is not invariant under a monotone transformation")
# Ties are averaged, not broken arbitrarily.
check(abs(S.spearman(np.array([1.0, 1.0, 2.0, 3.0]),
                     np.array([5.0, 5.0, 6.0, 7.0])) - 1.0) < 1e-12,
      "tied ranks are not handled")
check(np.isnan(S.spearman(np.array([1.0]), np.array([2.0]))),
      "spearman of a single point should be nan")

try:
    from scipy.stats import spearmanr
except ImportError:
    pass                       # scipy is not a dependency; the checks above stand
else:
    for seed in range(5):
        local = np.random.default_rng(seed)
        a = local.normal(size=40).round(1)      # rounding forces ties
        b = local.normal(size=40).round(1)
        check(abs(S.spearman(a, b) - spearmanr(a, b).statistic) < 1e-12,
              "spearman disagrees with scipy")

print("ok")
