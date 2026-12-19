"""Frame sampling: the endpoints survive, and each strategy thins as it claims.

Sampling exists because consecutive ionic steps of a relaxation are
near-duplicates.  What must never be lost is the first frame (the most
informative, furthest from the minimum) and the last (the relaxed endpoint the
ranking metric is computed at) -- so those are checked for every strategy,
including the degenerate short-trajectory cases where a naive stride would drop
one of them.
"""
import sys

import numpy as np
from ase import Atoms
from ase.calculators.singlepoint import SinglePointCalculator

sys.path.insert(0, sys.argv[1])
from pysod.mace.finetune import frames as F  # noqa: E402


def trajectory(n=40, seed=0, decay=True):
    """A relaxation: displacements and forces shrinking towards a minimum."""
    rng = np.random.default_rng(seed)
    base = np.array([[0.0, 0, 0], [2.0, 0, 0], [0, 2.0, 0], [0, 0, 2.0]])
    out, position = [], base.copy()
    for step in range(n):
        scale = 1.0 / (step + 1) if decay else 1.0
        position = position + rng.normal(0, 0.05 * scale, base.shape)
        atoms = Atoms("Li4", positions=position, cell=np.eye(3) * 8.0, pbc=True)
        atoms.calc = SinglePointCalculator(
            atoms, energy=-10.0 - step, forces=rng.normal(0, 0.4 * scale, base.shape))
        out.append(atoms)
    return out


def check(condition, message):
    if not condition:
        raise SystemExit(f"FAIL: {message}")


traj = trajectory()

# Every strategy keeps both endpoints.  This is the invariant the ranking metric
# depends on: without the last frame there is no relaxed geometry to rank at.
for spec in ("all", "stride:5", "stride:1000", "displacement:0.02",
             "displacement:100.0", "fmax:6", "fmax:2"):
    kept = F.select_frames(traj, spec)
    check(kept == sorted(set(kept)), f"{spec}: indices not sorted and unique")
    check(kept[0] == 0, f"{spec}: dropped the first frame")
    check(kept[-1] == len(traj) - 1, f"{spec}: dropped the last frame")
    check(all(0 <= i < len(traj) for i in kept), f"{spec}: index out of range")

# Short trajectories are returned whole: with two frames there is nothing to thin.
for length in (0, 1, 2):
    short = traj[:length]
    for spec in ("all", "stride:5", "displacement:0.02", "fmax:6"):
        check(F.select_frames(short, spec) == list(range(length)),
              f"{spec}: {length}-frame trajectory not returned whole")

# all keeps everything; stride keeps every Nth plus the endpoints.
check(F.select_frames(traj, "all") == list(range(len(traj))), "all dropped a frame")
stride = F.select_frames(traj, "stride:5")
check(stride == sorted(set(range(0, len(traj), 5)) | {0, len(traj) - 1}),
      "stride:5 did not keep every fifth frame")

# displacement:D is the claim that consecutive kept frames are at least D apart.
# The last frame is exempt -- it is kept because it is the endpoint, not because
# the structure moved.
for delta in (0.02, 0.05, 0.2):
    kept = F.select_frames(traj, f"displacement:{delta}")
    gaps = [F.max_displacement(traj[a], traj[b])
            for a, b in zip(kept[:-2], kept[1:-1])]
    check(all(gap >= delta - 1e-12 for gap in gaps),
          f"displacement:{delta} kept a frame closer than {delta} A")

# A larger threshold cannot keep more frames than a smaller one.
counts = [len(F.select_frames(traj, f"displacement:{d}")) for d in (0.01, 0.05, 0.2)]
check(counts == sorted(counts, reverse=True),
      f"displacement is not monotone in the threshold: {counts}")

# Subsampling is the point: on a decaying relaxation it must actually thin.
check(len(F.select_frames(traj, F.DEFAULT_SAMPLE)) < len(traj),
      "the default sampling kept every frame")

# fmax:N stratifies over the force range, so the kept frames must span it -- a
# strategy that returned only the near-equilibrium tail would defeat its purpose.
values = np.array([F.fmax_of(f) for f in traj])
kept = F.select_frames(traj, "fmax:6")
check(values[kept].max() >= values.max() - 1e-9, "fmax:6 missed the highest forces")
check(values[kept].min() <= values.min() + 1e-9, "fmax:6 missed the lowest forces")

# A trajectory that never moves has nothing to stratify: endpoints only.
flat = trajectory(n=10, decay=False)
for atoms in flat:
    atoms.calc = SinglePointCalculator(atoms, energy=-1.0,
                                       forces=np.zeros((len(atoms), 3)))
check(F.select_frames(flat, "fmax:6") == [0, len(flat) - 1],
      "fmax on a constant-force trajectory did not fall back to the endpoints")

# Minimum image: an atom that leaves the cell has not moved a cell length.
a = Atoms("Li", positions=[[0.1, 0, 0]], cell=np.eye(3) * 5.0, pbc=True)
b = Atoms("Li", positions=[[4.9, 0, 0]], cell=np.eye(3) * 5.0, pbc=True)
check(abs(F.max_displacement(a, b) - 0.2) < 1e-9,
      f"minimum image not applied: {F.max_displacement(a, b)}")

# A typo in -sample is an error before any file is read, not a silent default.
for bad in ("nonsense", "displacement:abc", "strides:4"):
    try:
        F.parse_strategy(bad)
    except ValueError:
        pass
    else:
        raise SystemExit(f"FAIL: {bad!r} was accepted as a sampling strategy")

print("ok")
