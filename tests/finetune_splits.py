"""Splitting for fine-tuning: by configuration, exactly once, stratified.

The failure this guards against is quiet and flattering.  Successive ionic steps
of one relaxation are near-duplicates, so a split that puts some frames of a
configuration in train and the rest in test reports an error several times better
than the truth.  Every check below is about that: folds partition the
configurations, no configuration is ever in two places, and each fold spans the
energy range rather than taking a contiguous slice of it.
"""
import sys

import numpy as np

sys.path.insert(0, sys.argv[1])
from pysod.mace.finetune import data as D  # noqa: E402


def check(condition, message):
    if not condition:
        raise SystemExit(f"FAIL: {message}")


def meta(sizes=(1, 7, 20, 20, 7, 1), seed=0):
    """Configuration metadata shaped like a real ensemble: few at the extremes."""
    rng = np.random.default_rng(seed)
    out = {}
    for level, count in enumerate(sizes):
        for index in range(count):
            key = f"n{2 * level:02d}/c{index + 1:03d}"
            out[key] = {
                "level": f"n{2 * level:02d}",
                "final_energy": float(-100 * level + rng.normal(0, 1.0)),
                "n_frames": int(rng.integers(5, 40)),
                "n_atoms": 48,
                "complete": True,
            }
    return out


records = meta()

for k in (2, 3, 5, 7):
    fold_of = D.stratified_folds(records, k, seed=1)

    # Every configuration is assigned, exactly once, to a real fold.
    check(set(fold_of) == set(records),
          f"k={k}: folds do not cover every configuration")
    check(all(0 <= f < k for f in fold_of.values()), f"k={k}: fold out of range")

    # The folds partition: as train/test splits they must never overlap, which is
    # what makes "held out exactly once" true.
    seen = set()
    for fold in range(k):
        test = {c for c, f in fold_of.items() if f == fold}
        check(not (test & seen), f"k={k}: fold {fold} repeats a configuration")
        seen |= test
    check(seen == set(records), f"k={k}: pooled folds are not the whole set")

    # Stratified within each level: every fold gets a share of every level that
    # has at least k configurations, so no fold is trained blind to a composition.
    for level in {m["level"] for m in records.values()}:
        members = [c for c in records if records[c]["level"] == level]
        if len(members) < k:
            continue
        per_fold = [sum(1 for c in members if fold_of[c] == fold) for fold in range(k)]
        check(min(per_fold) >= 1, f"k={k}, {level}: fold with no configuration")
        check(max(per_fold) - min(per_fold) <= 1,
              f"k={k}, {level}: folds unbalanced {per_fold}")

    # Stratified *by energy*: a fold must not be a contiguous slice of the energy
    # range.  Compare each fold's spread against the level's.
    for level in {m["level"] for m in records.values()}:
        members = [c for c in records if records[c]["level"] == level]
        if len(members) < 3 * k:
            continue
        energies = np.array([records[c]["final_energy"] for c in members])
        full = energies.max() - energies.min()
        for fold in range(k):
            chosen = np.array([records[c]["final_energy"] for c in members
                               if fold_of[c] == fold])
            check((chosen.max() - chosen.min()) > 0.5 * full,
                  f"k={k}, {level}, fold {fold}: covers only part of the energy range")

# Deterministic in the seed, and the seed actually changes something.
check(D.stratified_folds(records, 5, seed=3) == D.stratified_folds(records, 5, seed=3),
      "stratified_folds is not deterministic for a fixed seed")
check(D.stratified_folds(records, 5, seed=3) != D.stratified_folds(records, 5, seed=4),
      "the seed has no effect on the folds")

# Fewer than two folds is not a split.
try:
    D.stratified_folds(records, 1)
except ValueError:
    pass
else:
    raise SystemExit("FAIL: k=1 was accepted as a k-fold split")

# holdout is the same machinery: a configuration-level split, never a frame one.
for fraction in (0.1, 0.2, 0.5):
    split = D.holdout(records, fraction, seed=2)
    check(set(split) == set(records), f"holdout {fraction}: lost a configuration")
    check(set(split.values()) == {"train", "test"},
          f"holdout {fraction}: did not produce both splits")
    held = sum(1 for v in split.values() if v == "test")
    check(abs(held / len(records) - fraction) < 0.5 * fraction + 1.0 / len(records),
          f"holdout {fraction}: held out {held} of {len(records)}")

# A single configuration cannot straddle the split.  The frame index built by
# write_split keys on the configuration, so this is the property that matters:
# assignment is per configuration, and every frame of it follows.
split = D.holdout(records, 0.2, seed=2)
check(all(isinstance(v, str) for v in split.values()),
      "a configuration was assigned something other than one split")

print("ok")
