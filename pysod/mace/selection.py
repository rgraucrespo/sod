"""Choosing which configurations are worth calculating.

An enumerated SOD ensemble is usually far larger than the number of expensive
calculations anyone can afford.  This module decides which subset to spend them
on, using the frozen MACE descriptors of the configurations -- which cost no DFT
at all, so the choice can be made *before* committing to any of it.

It is deliberately ignorant of what you are going to calculate.  Selecting
configurations for DFT NMR shifts, for core-level energies, or for energies and
forces to fine-tune a potential with, is the same problem: cover the space of
atomic environments the ensemble contains, with as few calculations as possible.
Nothing here refers to a property.

The strategies
--------------
``coverage``     greedy facility location over atomic environments
``stratified``   a share of every composition level, at least one each
``random``       uniform over the ensemble
``degeneracy``   weighted by degeneracy, as genersod's -choose random

The last three are baselines.  They are here because a claim that coverage helps
is only meaningful against them.

Configurations you already know you want -- the composition endmembers, say, or
ones you calculated last year -- are passed separately as ``include``, and
compose with any strategy.  That is deliberately *not* a strategy of its own:
forcing and filling are orthogonal, and forcing has to happen **inside** the
selection rather than by taking a union afterwards.  A union would leave the
strategy ignorant of what the forced configurations already cover, and it would
spend its budget covering that ground twice.
"""

from __future__ import annotations

import random
from dataclasses import dataclass, field

import numpy as np

from pysod.structures import TrainLocalError

STRATEGIES = ("coverage", "stratified", "random", "degeneracy")
DEFAULT_STRATEGY = "coverage"


@dataclass
class Ensemble:
    """Everything selection needs about a project, and nothing about a property.

    ``rows`` holds one descriptor per *candidate atom* -- every atom of the
    chosen elements, or every atom if no element was named -- and ``atoms_of``
    says which rows belong to which configuration.
    """

    configs: list[str]
    level_of: dict
    atoms_of: dict
    rows: np.ndarray
    degeneracy: dict = field(default_factory=dict)

    @property
    def levels(self) -> list[str]:
        return sorted({self.level_of[c] for c in self.configs})

    def by_level(self) -> dict:
        out: dict[str, list[str]] = {}
        for config in self.configs:
            out.setdefault(self.level_of[config], []).append(config)
        return out

    def endmember_levels(self) -> set[str]:
        """The lowest and highest compositions present.

        These are the pure phases, one configuration each, and they are the
        compositions a model is most likely to be asked to extrapolate to if
        they are left out.  Deliberately just the two: "the outermost few
        levels" sounds equally reasonable but is not predictable, because how
        many configurations that pulls in depends on the ensemble -- in a
        17-level pyrochlore series, three levels from each end is nine
        configurations at one end and seventeen at the other.  Anything beyond
        the endmembers should be asked for by name.
        """
        levels = self.levels
        return {levels[0], levels[-1]} if levels else set()


# How much of the pairwise distance matrix to hold at once.  256 MiB of float32
# is ~67 M entries, which is a few hundred rows of a 100k-atom ensemble -- large
# enough that the BLAS call is efficient, small enough to be irrelevant beside
# the tables themselves.
CHUNK_BYTES = 256 * 1024 * 1024


def nearest_tables(rows: np.ndarray, configs, atoms_of) -> dict:
    """For each configuration, its similarity to every candidate environment.

    Standardised once, globally.  This is used only to *compare* environments;
    it fits nothing and needs no labels.

    Computed in row chunks rather than as one N x N matrix.  The square matrix is
    the thing that stops this scaling: 4023 configurations of 18 Li atoms is
    72 414 candidate atoms, whose distance matrix is 21 GB in float32 -- and the
    obvious expression builds two of them before reducing.  Chunking reduces each
    block into the per-configuration minima as it goes, so peak memory becomes
    the returned tables plus one chunk, and what used to be an out-of-memory
    error is a minute of arithmetic.  The result is identical.
    """
    scale = np.where(rows.std(axis=0) > 1e-12, rows.std(axis=0), 1.0)
    scaled = ((rows - rows.mean(axis=0)) / scale).astype(np.float32)
    squared = (scaled * scaled).sum(axis=1)

    order = list(configs)
    columns = [np.asarray(atoms_of[c], dtype=np.intp) for c in order]
    total = scaled.shape[0]
    best = np.empty((len(order), total), dtype=np.float32)

    per_chunk = max(1, int(CHUNK_BYTES // (max(total, 1) * 4)))
    for start in range(0, total, per_chunk):
        stop = min(start + per_chunk, total)
        block = (
            squared[start:stop, None] + squared[None, :] - 2.0 * (scaled[start:stop] @ scaled.T)
        )
        np.maximum(block, 0.0, out=block)
        for index, atoms in enumerate(columns):
            best[index, start:stop] = block[:, atoms].min(axis=1)
    np.sqrt(best, out=best)
    np.negative(best, out=best)
    return {config: best[index] for index, config in enumerate(order)}


def coverage(ensemble: Ensemble, n: int, seed: int = 42, forced=(), nearest=None,
             target: float | None = None, curve: list | None = None) -> set:
    """Greedy facility location over atomic environments, picking configurations.

    A configuration hands over a whole bundle of environments at once, so the
    gain from calculating it is how much it improves the coverage of every
    environment in the ensemble -- not how far its own average sits from the
    others.  That is the right objective when what you are going to fit is a
    per-atom quantity.

    *n* is the budget.  *target*, if given, is a fraction of achievable coverage
    at which to stop early -- see :func:`coverage_fraction` -- so the two
    together read as "cover this much, but never calculate more than this many".
    *curve*, if given, is filled with one ``(count, coverage)`` pair per pick, so
    the caller can show where the selection stopped paying.
    """
    nearest = nearest if nearest is not None else nearest_tables(
        ensemble.rows, ensemble.configs, ensemble.atoms_of)
    chosen = set(forced) or {random.Random(seed).choice(ensemble.configs)}
    if len(chosen) > n:
        raise TrainLocalError(
            f"{len(chosen)} configurations are forced but the budget is {n}. "
            "Raise the budget or choose a strategy that forces fewer."
        )
    cover = None
    for config in sorted(chosen):
        cover = nearest[config] if cover is None else np.maximum(nearest[config], cover)

    # F of the starting point. Coverage is measured against this, so a selection
    # is scored by what it added to what was already there -- which is also what
    # makes -include compose with a target rather than fight it.
    start = float(cover.sum())
    if curve is not None:
        curve.append((len(chosen), 0.0))

    while len(chosen) < n:
        best, best_gain = None, -np.inf
        for config in ensemble.configs:
            if config in chosen:
                continue
            gain = float(np.maximum(nearest[config], cover).sum() - cover.sum())
            if gain > best_gain:
                best, best_gain = config, gain
        chosen.add(best)
        cover = np.maximum(nearest[best], cover)
        reached = coverage_fraction(float(cover.sum()), start)
        if curve is not None:
            curve.append((len(chosen), reached))
        if target is not None and reached >= target:
            break
    return chosen


def coverage_fraction(value: float, start: float) -> float:
    """How far a selection has come from one configuration towards all of them.

    ``F = -sum_i min_a ||x_i - x_a||`` is zero when every configuration has been
    calculated, because then every atom covers itself, and most negative at the
    start.  So the achievable range is exactly ``0 - F(start)`` and

        coverage = (F(S) - F(start)) / (0 - F(start)) = 1 - F(S)/F(start)

    runs from 0 to 1 with no threshold to choose.  "80 % coverage" therefore
    means 80 % of the improvement available between calculating one
    configuration and calculating the whole ensemble -- a statement about this
    ensemble, not about an absolute distance in descriptor space, which is what
    makes it comparable between systems.
    """
    if start >= 0.0:
        # Every atom already covers itself: one configuration, or identical ones.
        return 1.0
    return max(0.0, min(1.0, 1.0 - value / start))


def stratified(ensemble: Ensemble, n: int, seed: int = 42, **_) -> set:
    """A share of every composition, and never none of one."""
    rng = random.Random(seed)
    by_level = ensemble.by_level()
    chosen: set[str] = set()
    for members in by_level.values():
        share = max(1, round(n * len(members) / len(ensemble.configs)))
        chosen |= set(rng.sample(members, min(share, len(members))))
    pool = [c for c in ensemble.configs if c not in chosen]
    while len(chosen) < n and pool:
        chosen.add(pool.pop(rng.randrange(len(pool))))
    while len(chosen) > n:
        chosen.discard(rng.choice(sorted(chosen)))
    return chosen


def uniform(ensemble: Ensemble, n: int, seed: int = 42, **_) -> set:
    return set(random.Random(seed).sample(ensemble.configs, n))


def degeneracy_weighted(ensemble: Ensemble, n: int, seed: int = 42, **_) -> set:
    """Without replacement, weighted by degeneracy.

    The same exponential race genersod uses for ``-choose random``: a
    configuration standing for more microstates is more likely to be picked,
    because it carries more weight in any ensemble average.
    """
    if not ensemble.degeneracy:
        raise TrainLocalError(
            "the degeneracy strategy needs the ENSEMBLE files, which were not read"
        )
    rng = random.Random(seed)
    order = sorted(
        ensemble.configs,
        key=lambda c: rng.expovariate(1.0) / max(ensemble.degeneracy[c], 1),
    )
    return set(order[:n])


def _without(ensemble: Ensemble, drop: set) -> Ensemble:
    """The same ensemble with some configurations removed.  Row indices are kept."""
    remaining = [c for c in ensemble.configs if c not in drop]
    return Ensemble(
        configs=remaining,
        level_of={c: ensemble.level_of[c] for c in remaining},
        atoms_of={c: ensemble.atoms_of[c] for c in remaining},
        rows=ensemble.rows,
        degeneracy={c: v for c, v in ensemble.degeneracy.items() if c in remaining},
    )


def select(ensemble: Ensemble, n: int, strategy: str = DEFAULT_STRATEGY,
           seed: int = 42, include=(), nearest=None,
           target: float | None = None, curve: list | None = None) -> set:
    """Choose ``n`` configurations, keeping any that ``include`` insists on.

    Forcing happens here rather than by unioning afterwards: coverage has to
    know what the forced configurations already cover, or it spends part of the
    budget covering that ground a second time.
    """
    if n < 1 or n > len(ensemble.configs):
        raise TrainLocalError(
            f"budget of {n} configurations is outside 1..{len(ensemble.configs)}"
        )
    table = {
        "coverage": coverage,
        "stratified": stratified,
        "random": uniform,
        "degeneracy": degeneracy_weighted,
    }
    if strategy not in table:
        raise TrainLocalError(
            f"unknown strategy {strategy!r}. Choose one of: {', '.join(STRATEGIES)}"
        )

    forced = set(include)
    unknown = sorted(forced - set(ensemble.configs))
    if unknown:
        raise TrainLocalError(
            f"cannot include {', '.join(unknown[:5])}"
            + (f" and {len(unknown) - 5} more" if len(unknown) > 5 else "")
            + ": not among the candidate configurations."
        )
    if len(forced) > n:
        raise TrainLocalError(
            f"{len(forced)} configurations are required by -include but the budget "
            f"is {n}. Raise the budget, or require fewer."
        )

    if strategy == "coverage":
        return coverage(ensemble, n, seed, forced=forced, nearest=nearest,
                        target=target, curve=curve)
    if target is not None:
        raise TrainLocalError(
            f"-coverage is a stopping rule for the coverage strategy, and "
            f"{strategy!r} does not measure coverage. Drop -coverage, or use "
            "-strategy coverage."
        )
    if len(forced) == n:
        return forced
    return forced | table[strategy](_without(ensemble, forced), n - len(forced), seed)
