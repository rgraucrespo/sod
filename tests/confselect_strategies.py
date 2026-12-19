"""Configuration selection: budgets are honoured, and coverage actually covers.

The strategies are cheap to get subtly wrong -- returning the wrong count,
quietly dropping a forced configuration, or "covering" in a way that is no
better than drawing at random.  The last is the one that matters, so it is
measured rather than assumed.
"""
import sys

import numpy as np

sys.path.insert(0, sys.argv[1])
import pysod.mace.selection as C  # noqa: E402
from pysod.structures import TrainLocalError  # noqa: E402


# Level sizes like a real substitutional ensemble: a handful of configurations
# at the composition extremes, many in the middle.
SIZES = (1, 3, 8, 20, 20, 8, 3, 1)


def ensemble(sizes=SIZES, atoms=6, dim=16, seed=0):
    """Configurations whose environments sit in composition-dependent clusters.

    That is the structure a real ensemble has: configurations at the same
    composition resemble each other more than they resemble distant ones.
    """
    rng = np.random.default_rng(seed)
    configs, level_of, atoms_of, rows, degeneracy = [], {}, {}, [], {}
    for level, count in enumerate(sizes):
        centre = rng.normal(size=dim) * 4.0
        for index in range(count):
            rel = f"n{level:02d}/c{index + 1:02d}"
            configs.append(rel)
            level_of[rel] = f"n{level:02d}"
            atoms_of[rel] = np.arange(len(rows), len(rows) + atoms)
            offset = rng.normal(size=dim)
            rows.extend(centre + offset + rng.normal(size=(atoms, dim)) * 0.2)
            degeneracy[rel] = 1 + index
    return C.Ensemble(configs=configs, level_of=level_of, atoms_of=atoms_of,
                      rows=np.array(rows), degeneracy=degeneracy)


data = ensemble()
nearest = C.nearest_tables(data.rows, data.configs, data.atoms_of)

# Every strategy returns exactly the budget asked for, from the candidates.
for strategy in C.STRATEGIES:
    for budget in (1, 30, len(data.configs)):
        chosen = C.select(data, budget, strategy, seed=3)
        assert len(chosen) == budget, (strategy, budget, len(chosen))
        assert chosen <= set(data.configs), strategy

# Inclusion is orthogonal to the strategy: whatever is required must come back,
# with every strategy, and the budget must still be exactly honoured.
endmembers = {c for c in data.configs if data.level_of[c] in data.endmember_levels()}
required = endmembers | {"n03/c05", "n04/c11"}
for strategy in C.STRATEGIES:
    chosen = C.select(data, 24, strategy, seed=5, include=required)
    assert required <= chosen, (strategy, sorted(required - chosen))
    assert len(chosen) == 24, (strategy, len(chosen))

# The endmembers are the two extreme compositions and nothing else: how much of
# the budget that costs must not depend on the shape of the ensemble.
assert data.endmember_levels() == {"n00", "n07"}, data.endmember_levels()
assert len(endmembers) == SIZES[0] + SIZES[-1]

# A budget too small for what it is required to contain is a contradiction, and
# is reported as one rather than quietly truncated.
try:
    C.select(data, len(required) - 1, "coverage", include=required)
except TrainLocalError as exc:
    assert "-include" in str(exc), str(exc)
else:
    raise SystemExit("a required configuration was silently dropped")

# Requiring something that is not a candidate is an error, not a no-op.
try:
    C.select(data, 10, "coverage", include={"n99/c1"})
except TrainLocalError as exc:
    assert "n99/c1" in str(exc), str(exc)
else:
    raise SystemExit("accepted a configuration that does not exist")

# Budgets outside the ensemble are refused rather than silently clamped.
for budget in (0, -1, len(data.configs) + 1):
    try:
        C.select(data, budget, "random")
    except TrainLocalError:
        pass
    else:
        raise SystemExit(f"accepted a budget of {budget}")
try:
    C.select(data, 10, "no-such-strategy")
except TrainLocalError:
    pass
else:
    raise SystemExit("accepted an unknown strategy")

# Coverage is deterministic once its starting point is fixed.
forced = [data.configs[0]]
assert C.coverage(data, 20, forced=forced, nearest=nearest) == \
       C.coverage(data, 20, forced=forced, nearest=nearest)


def spread(chosen):
    """Mean distance from every environment to the nearest chosen one."""
    cover = None
    for config in chosen:
        cover = nearest[config] if cover is None else np.maximum(nearest[config], cover)
    return float(-cover.mean())


# The point of coverage: it must leave the ensemble better covered than a random
# draw of the same size.  Compared against twelve draws, because one proves nothing.
budget = 16
by_coverage = spread(C.select(data, budget, "coverage", seed=0, nearest=nearest))
random_draws = [spread(C.select(data, budget, "random", seed=s)) for s in range(12)]
assert by_coverage < min(random_draws), (by_coverage, min(random_draws))

# And it should beat stratified sampling, which knows only the composition.
stratified = [spread(C.select(data, budget, "stratified", seed=s)) for s in range(12)]
assert by_coverage < np.mean(stratified), (by_coverage, np.mean(stratified))

# Degeneracy weighting needs the ENSEMBLE data, and says so when it is absent.
bare = C.Ensemble(configs=data.configs, level_of=data.level_of,
                  atoms_of=data.atoms_of, rows=data.rows)
try:
    C.select(bare, 5, "degeneracy")
except TrainLocalError:
    pass
else:
    raise SystemExit("degeneracy weighting ran without degeneracies")

# ── the -elements option ──────────────────────────────────────────────────────
#
# Which environments coverage is over is the one choice the tool offers beyond
# the budget, so the ways of spelling it have to agree, and anything that is not
# an element has to be refused by name rather than much later as "no
# configuration contains any of the requested elements".
import pysod.mace.confselect as CS  # noqa: E402

assert CS.parse_elements(None) is None
assert CS.parse_elements(["all"]) is None, "the default spelling must mean every atom"
assert CS.parse_elements(["ALL"]) is None, "'all' should not be case-sensitive"
assert CS.parse_elements([]) is None
# Commas and spaces are the same thing: argparse hands over a list either way.
assert CS.parse_elements(["Li"]) == {"Li"}
assert CS.parse_elements(["Li,O"]) == {"Li", "O"}
assert CS.parse_elements(["Li", "O"]) == {"Li", "O"}
assert CS.parse_elements(["Li,O", "Ta"]) == {"Li", "O", "Ta"}
assert CS.parse_elements("Li,O") == {"Li", "O"}          # as a settings-file string

# ── chunked distance tables ──────────────────────────────────────────────────

# The whole-matrix form this replaced is the reference: it is what the selection
# was validated against, and it is still correct at a size that fits in memory.

def _whole_matrix_tables(rows, configs, atoms_of):
    scale = np.where(rows.std(axis=0) > 1e-12, rows.std(axis=0), 1.0)
    scaled = ((rows - rows.mean(axis=0)) / scale).astype(np.float32)
    squared = (scaled * scaled).sum(axis=1)
    distance = np.maximum(
        squared[:, None] + squared[None, :] - 2.0 * (scaled @ scaled.T), 0.0
    )
    return {c: -np.sqrt(distance[:, atoms_of[c]].min(axis=1)) for c in configs}


chunk_case = ensemble(seed=3)
reference = _whole_matrix_tables(
    chunk_case.rows, chunk_case.configs, chunk_case.atoms_of
)
produced = C.nearest_tables(
    chunk_case.rows, chunk_case.configs, chunk_case.atoms_of
)
assert set(produced) == set(reference)
for config in reference:
    assert np.array_equal(produced[config], reference[config]), (
        f"{config}: chunked tables differ from the whole-matrix form at the "
        "default chunk size"
    )

# Forcing many chunks must not change which configurations are selected. Float32
# accumulation order moves the last digits, so the tables are compared loosely
# and the *selection* -- the thing that matters -- exactly.
original_chunk = C.CHUNK_BYTES
try:
    C.CHUNK_BYTES = 2048
    small = C.nearest_tables(
        chunk_case.rows, chunk_case.configs, chunk_case.atoms_of
    )
    for config in reference:
        assert np.allclose(small[config], reference[config], atol=1e-2), config
    assert C.select(chunk_case, 12, "coverage", 7, nearest=small) == C.select(
        chunk_case, 12, "coverage", 7, nearest=reference
    ), "chunk size changed the selected set"
finally:
    C.CHUNK_BYTES = original_chunk


# ── the coverage target ──────────────────────────────────────────────────────

target_case = ensemble(seed=5)
total = len(target_case.configs)

whole = []
C.select(target_case, total, "coverage", 11, curve=whole)
assert len(whole) == total, f"{len(whole)} curve points for {total} picks"
assert whole[0][1] == 0.0, "coverage should start from zero at the first pick"
assert all(b >= a for (_, a), (_, b) in zip(whole, whole[1:])), (
    "coverage must be monotone: facility location is submodular, so a later "
    "pick can never reduce what is covered"
)
assert whole[-1][1] > 0.99, whole[-1][1]

for target in (0.4, 0.6, 0.85):
    curve = []
    picked = C.select(target_case, total, "coverage", 11, target=target, curve=curve)
    assert curve[-1][1] >= target, (target, curve[-1][1])
    # Stopped as soon as the target was met, not later.
    assert len(curve) < 2 or curve[-2][1] < target, (
        f"target {target} overshot: {curve[-2][1]} already met it"
    )
    assert len(picked) == curve[-1][0]

# The budget is a cap: whichever comes first.
capped = []
picked = C.select(target_case, 4, "coverage", 11, target=0.99, curve=capped)
assert len(picked) == 4, len(picked)
assert capped[-1][1] < 0.99

# A target with no coverage to measure is refused rather than ignored.
for strategy in ("random", "stratified"):
    try:
        C.select(target_case, 5, strategy, 11, target=0.8)
    except TrainLocalError as exc:
        assert "-coverage" in str(exc), exc
    else:
        raise SystemExit(f"-coverage was accepted with -strategy {strategy}")

# coverage_fraction is defined against the starting point, so a degenerate
# ensemble that already covers itself reports 1 rather than dividing by zero.
assert C.coverage_fraction(0.0, 0.0) == 1.0
assert C.coverage_fraction(-5.0, -10.0) == 0.5
assert C.coverage_fraction(0.0, -10.0) == 1.0


# Everything rejected raises rather than selecting on a set that cannot match.
# The workflow raises and the command-line skin turns that into an exit status,
# so the exception is what this checks -- an importable workflow that called
# sys.exit would take a notebook's kernel with it.
for bad in (["Xx"], ["Li", "n04"], ["Li", "all"]):
    try:
        CS.parse_elements(bad)
    except ValueError:
        pass
    else:
        raise SystemExit(f"-elements {bad} was accepted")

print("ok")
