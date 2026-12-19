"""Choosing which frames of a relaxation trajectory to keep.

Successive ionic steps of a DFT relaxation are near-duplicates.  Measured on a
typical SOD/VASP relaxation set (LTPO, 30 trajectories, 550 consecutive pairs):

    consecutive-frame max atomic displacement: median 0.005 A
      80% of pairs move < 0.01 A, 96% < 0.02 A, 100% < 0.05 A
    median |dE| between consecutive frames: ~1 meV

That energy difference is below the accuracy a fine-tuned model reaches
(~8 meV/cell), so consecutive frames carry no independent energy information.
Information is also front-loaded: the first fifth of a trajectory spans
fmax ~0.25 eV/A while the last fifth crawls around ~0.07.

Keeping every frame is therefore not free.  It is not *wrong* the way a leaky
split is wrong -- but it over-represents the near-equilibrium region in the loss
and costs training time proportionally.

Strategies, all of which always keep the first and last frame (the first is the
most informative, and the last is the relaxed endpoint the ranking metric uses):

``all``            every frame -- the baseline.
``stride:N``       every Nth frame.  Cheap, but blind: it thins the informative
                   early frames at the same rate as the redundant late ones.
``displacement:D`` keep a frame once the structure has moved more than D
                   angstrom (max atom, minimum image) since the last kept frame.
                   Adapts to the trajectory: dense early, sparse late.
``fmax:N``         stratify into N bins spanning the trajectory's fmax range and
                   keep one frame per bin.  Targets force-space coverage, which
                   is what the force loss needs.

``displacement:0.02`` is the default.  On LTPO it kept 27% of the frames and was
*better* than keeping all of them at matched optimizer steps -- 5.6 against
6.2 meV/cell -- because the frames it removes are the redundant near-equilibrium
ones that skew the loss.  The advantage is modest (~10%) and was measured on one
dataset, so read it as "subsampling is safe and much cheaper" rather than as a
large effect.

This module is deliberately model-free: numpy and ASE only, no MACE, no GPU.
"""

from __future__ import annotations

import numpy as np
from ase import Atoms

DEFAULT_SAMPLE = "displacement:0.02"
STRATEGIES = ("all", "stride", "displacement", "fmax")


def max_displacement(a: Atoms, b: Atoms) -> float:
    """Largest atomic displacement between two frames, minimum image."""
    delta = b.get_positions() - a.get_positions()
    cell = b.get_cell().array
    if np.abs(np.linalg.det(cell)) < 1e-8:
        return float(np.linalg.norm(delta, axis=1).max())
    frac = np.linalg.solve(cell.T, delta.T).T
    frac -= np.round(frac)
    return float(np.linalg.norm(frac @ cell, axis=1).max())


def fmax_of(atoms: Atoms) -> float:
    """Largest force magnitude on any atom, or NaN when forces are unavailable."""
    try:
        return float(np.linalg.norm(atoms.get_forces(), axis=1).max())
    except Exception:
        return float("nan")


def parse_strategy(spec: str) -> tuple[str, float]:
    """``"displacement:0.02"`` -> ``("displacement", 0.02)``.

    Validating here rather than at the first trajectory means a typo in
    ``-sample`` is caught before any file is read.
    """
    text = str(spec).strip()
    name, _, value = text.partition(":")
    name = name.strip().lower()
    if name not in STRATEGIES:
        raise ValueError(
            f"unknown frame-sampling strategy {spec!r}. "
            f"Use one of: all, stride:N, displacement:D, fmax:N"
        )
    if not value:
        return name, 0.0
    try:
        return name, float(value)
    except ValueError:
        raise ValueError(f"{spec!r}: {value!r} is not a number") from None


def select_frames(frames: list[Atoms], spec: str = "all") -> list[int]:
    """Indices of the frames to keep, always including the first and last."""
    n = len(frames)
    if n <= 2:
        return list(range(n))
    name, value = parse_strategy(spec)

    if name == "all":
        return list(range(n))

    if name == "stride":
        step = max(1, int(value))
        return sorted(set(range(0, n, step)) | {0, n - 1})

    if name == "displacement":
        delta = value if value > 0 else 0.02
        keep = [0]
        anchor = frames[0]
        for i in range(1, n - 1):
            if max_displacement(anchor, frames[i]) >= delta:
                keep.append(i)
                anchor = frames[i]
        keep.append(n - 1)
        return keep

    # fmax
    bins = max(2, int(value) if value else 6)
    values = np.array([fmax_of(f) for f in frames])
    finite = np.isfinite(values)
    if not finite.any():
        return list(range(n))
    lo, hi = values[finite].min(), values[finite].max()
    if hi - lo < 1e-12:
        return sorted({0, n - 1})
    # Log spacing: fmax falls roughly geometrically along a relaxation.
    edges = np.geomspace(max(lo, 1e-4), hi, bins + 1)
    keep = {0, n - 1}
    for b in range(bins):
        inside = np.where(finite & (values >= edges[b]) & (values < edges[b + 1]))[0]
        if inside.size:
            keep.add(int(inside[len(inside) // 2]))      # representative of the bin
    return sorted(keep)


def describe(frames: list[Atoms], kept: list[int]) -> str:
    """One line for a progress report: how many frames, and how far apart."""
    if len(kept) < 2:
        return f"{len(kept)}/{len(frames)} frames"
    steps = [max_displacement(frames[a], frames[b]) for a, b in zip(kept[:-1], kept[1:])]
    return f"{len(kept)}/{len(frames)} frames, median gap {np.median(steps):.3f} A"
