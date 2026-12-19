"""Low-data behaviour: explicit statuses, and no invented generalisation."""
import sys

import numpy as np

sys.path.insert(0, sys.argv[1])
import pysod.mace.readout as M  # noqa: E402


def make(n_groups, per=4, dim=6, seed=5):
    rng = np.random.default_rng(seed)
    weights = rng.normal(size=dim)
    X, y, rels, groups, atoms = [], [], [], [], []
    for group in range(n_groups):
        base = rng.normal(size=dim)
        for atom in range(per):
            row = base + rng.normal(size=dim) * 0.3
            X.append(row)
            y.append(float(row @ weights))
            rels.append(f"n0/c{group + 1}")
            groups.append(f"n0/c{group + 1}")
            atoms.append(atom + 1)
    return np.array(X), np.array(y), rels, groups, atoms


expected = {
    1: ("single_group", "training_only"),
    2: ("leave_one_group_out", "fixed_parameter_cv"),
    3: ("leave_one_group_out", "fixed_parameter_cv"),
    4: ("nested_grouped_cv", "outer_cv"),
}
for n_groups, (protocol, kind) in expected.items():
    X, y, rels, groups, atoms = make(n_groups)
    result = M.assess_element("Sn", X, y, rels, groups, atoms, units="ppm", seed=3)
    metrics = result.metrics
    assert metrics["protocol"] == protocol, (n_groups, metrics["protocol"])
    assert metrics["assessment_kind"] == kind, (n_groups, metrics["assessment_kind"])
    assert np.isfinite(result.model.predict(X)).all(), n_groups
    if n_groups == 1:
        # Nothing can be held out, so nothing may be reported as held out.
        assert metrics["held_out"]["mae"] is None
        assert metrics["notes"], "a training-only result must say so"
    else:
        assert metrics["held_out"]["mae"] is not None
    if n_groups in (2, 3):
        assert any("tuning is disabled" in note for note in metrics["notes"])

# A single label: a constant fit, and it says so.
X = np.random.default_rng(0).normal(size=(1, 6))
result = M.assess_element("Sn", X, np.array([300.0]), ["n0/c1"], ["n0/c1"], [1], units="ppm")
assert result.metrics["assessment_kind"] == "training_only"
assert abs(float(result.model.predict(X)[0]) - 300.0) < 1e-9

# A constant target and a constant feature column together.
X = np.random.default_rng(0).normal(size=(12, 5))
X[:, 3] = 2.0
groups = [f"n0/c{i // 4 + 1}" for i in range(12)]
result = M.assess_element(
    "Sn", X, np.full(12, 300.0), groups, groups, list(range(1, 13)), units="ppm"
)
assert np.allclose(result.model.predict(X), 300.0)
assert result.metrics["held_out"]["r2"] is None, "R2 is undefined on a constant target"
assert any("identical" in note for note in result.metrics["notes"])
assert any("constant" in note for note in result.metrics["notes"])

print("ok")
