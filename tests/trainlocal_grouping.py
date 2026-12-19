"""A configuration is the unit of validation, and held-out labels stay out.

One DFT calculation returns the property for every target atom in a
configuration, so those atoms share a calculation and are not independent
samples.  The decisive check here corrupts only the held-out targets of one
outer fold: if preprocessing, alpha selection or the fit had seen them, that
fold's predictions would move.
"""
import sys

import numpy as np

sys.path.insert(0, sys.argv[1])
import pysod.mace.readout as M  # noqa: E402


def make(n_groups=10, per=8, dim=20, seed=1):
    """Atoms of a configuration share a base environment, as they really do."""
    rng = np.random.default_rng(seed)
    weights = rng.normal(size=dim)
    X, y, rels, groups, atoms = [], [], [], [], []
    for group in range(n_groups):
        base = rng.normal(size=dim) * 1.5
        for atom in range(per):
            row = base + rng.normal(size=dim) * 0.4
            X.append(row)
            y.append(float(row @ weights) + rng.normal() * 0.05)
            rels.append(f"n04/c{group + 1:02d}")
            groups.append(f"n04/c{group + 1:02d}")
            atoms.append(atom + 1)
    return np.array(X), np.array(y), rels, groups, atoms


X, y, rels, groups, atoms = make()
result = M.assess_element("Sn", X, y, rels, groups, atoms, units="ppm", seed=42)

folds = {}
for prediction in result.validation:
    folds.setdefault(prediction.fold, set()).add(prediction.group)
everything = set(groups)
assert set().union(*folds.values()) == everything, "some group was never held out"
for fold, held in folds.items():
    assert held.isdisjoint(everything - held), f"fold {fold} appears on both sides"

# If the readout could not beat predicting the training mean, the leak test
# below would pass for the wrong reason.
assert result.metrics["held_out"]["mae"] < result.metrics["baseline_training_mean"]["mae"]

poisoned = y.copy()
poisoned[np.array([group in folds[0] for group in groups])] += 1e6
after = M.assess_element("Sn", X, poisoned, rels, groups, atoms, units="ppm", seed=42)
was = {(p.rel, p.atom_index): p.prediction for p in result.validation if p.fold == 0}
now = {(p.rel, p.atom_index): p.prediction for p in after.validation if p.fold == 0}
assert was.keys() == now.keys()
worst = max(abs(was[key] - now[key]) for key in was)
assert worst == 0.0, f"outer held-out labels reached the fit ({worst})"
assert (result.metrics["selected"]["per_outer_fold"][0]
        == after.metrics["selected"]["per_outer_fold"][0]), "alpha selection leaked"

# A recorded split must be reproducible from its seed alone.
assignment = M.assign_folds(groups, 5, 42)
assert assignment == M.assign_folds(groups, 5, 42)
assert assignment != M.assign_folds(groups, 5, 43)

# Grouping by composition holds out whole levels instead of configurations.
levels = [rel.split("/")[0] for rel in rels]
by_level = M.assess_element("Sn", X, y, rels, levels, atoms, units="ppm", seed=42)
assert by_level.metrics["n_groups"] == 1
assert by_level.metrics["assessment_kind"] == "training_only"

print("ok")
