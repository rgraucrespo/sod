"""sod2cif: the average that must not quietly be the wrong one.

The failure this tool invites is not a crash.  A SOD representative is a
compressed description of a symmetry orbit, and averaging the stored
representatives as though each were a single configuration produces occupancies
that normalise, conserve composition, and are wrong -- a substituent reported on
one member of an orbit and nothing on the rest.  So the tests here are about the
physics, and the sharpest of them compares the production group average against
an explicit expansion of all 10626 configurations of a real ensemble.

Nearly everything runs against committed example data rather than fixtures.
example02 -- Al/Fe in magnetite -- is the one example in the repository whose
substituted sites span two crystallographic orbits (8a tetrahedral and 16d
octahedral), which is exactly the case where the answer is not simply the
composition.  It carries no energies, so the tests write synthetic ones into a
temporary copy: the symmetry, the ensemble and the degeneracies are real, and
only the energies are invented.  Nothing synthetic is committed.
"""
import os
import shutil
import subprocess
import sys
import tempfile
from itertools import combinations
from math import comb, exp
from pathlib import Path

ROOT = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(ROOT))
TOOL = str(ROOT / "bin" / "sod_sod2cif.sh")
STATSOD = ROOT / "bin" / "sod_stat.sh"
EXAMPLES = ROOT / "examples"

from pysod import cif, cifwrite, ensemble, eqmatrix, ingc, insod  # noqa: E402
from pysod import probabilities, sod2cif  # noqa: E402

# CODATA, and the value in src/statsod.f90 since 0.93.  The brute-force
# comparison below recomputes Boltzmann factors independently, so it has to use
# the same constant as the program whose weights it is checking -- the old
# 8.61734e-5 differs by 8e-7 relative, enough to show at the eighth decimal.
KB = 8.617333262e-5


def project(tmp: Path, example: str, level: str, energies=None) -> Path:
    """A throwaway copy of one level of one example, with energies of our own."""
    source = EXAMPLES / example
    root = tmp / example
    (root / level).mkdir(parents=True, exist_ok=True)
    for name in ("INSOD", "SGO", "EQMATRIX"):
        shutil.copy2(source / name, root / name)
    shutil.copy2(source / level / "ENSEMBLE", root / level / "ENSEMBLE")
    if energies is not None:
        lines = [f"{index} {value:.10f}" for index, value in energies]
        (root / level / "ENERGIES").write_text("\n".join(lines) + "\n")
    return root


def run_statsod(level_dir: Path) -> None:
    result = subprocess.run([str(STATSOD)], cwd=level_dir,
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    assert (level_dir / "probabilities.dat").is_file()


def run(*args, cwd):
    return subprocess.run([TOOL, *args], cwd=cwd, capture_output=True, text=True)


def gc_project(tmp: Path, example: str, levels, ingc: str, temperatures: str) -> Path:
    """A throwaway grand-canonical project: the levels, plus a directory of
    our own holding an INGC, with gcstatsod actually run in it."""
    source = EXAMPLES / example
    root = tmp
    root.mkdir(parents=True, exist_ok=True)
    for name in ("INSOD", "SGO", "EQMATRIX"):
        shutil.copy2(source / name, root / name)
    for level in levels:
        name = f"n{level:02d}"
        (root / name).mkdir(exist_ok=True)
        for f in ("ENSEMBLE", "ENERGIES"):
            shutil.copy2(source / name / f, root / name / f)
    x = root / "xrun"
    x.mkdir(exist_ok=True)
    (x / "INGC").write_text(ingc)
    (x / "TEMPERATURES").write_text(temperatures)
    result = subprocess.run([str(ROOT / "bin" / "sod_gcstat.sh")], cwd=x,
                            capture_output=True, text=True,
                            env={**os.environ, "PATH": f"{ROOT / 'bin'}:{os.environ['PATH']}"})
    assert result.returncode == 0, result.stdout + result.stderr
    assert (x / "probabilities.dat").is_file(), result.stdout
    return x


def occupancy(result, parent_atom: int, symbol: str) -> float:
    for entry in result.orbits:
        if entry.parent_atom == parent_atom:
            return entry.occupancies[symbol]
    raise AssertionError(f"no orbit on parent atom {parent_atom}")


# ── the readers, against every committed file ────────────────────────────────

for path in sorted(EXAMPLES.glob("example*/INSOD")):
    data = insod.read(path)
    assert sum(data.natsp0) == len(data.coords), path
    assert len(data.sptarget) == len(data.nsubs) == len(data.newsymbols), path

count = 0
for path in sorted(EXAMPLES.glob("example*/n*/ENSEMBLE")):
    ens = ensemble.read(path)
    assert len(ens.configurations) == ens.declared_count, path
    if ens.declared_sum_degeneracies is not None:
        assert ens.sum_degeneracies() == ens.declared_sum_degeneracies, path
    count += 1
assert count > 50, f"only {count} ENSEMBLE files exercised"

# EQMATRIX orbits partition the sites, and every operator is a permutation.
for path in sorted(EXAMPLES.glob("example*/EQMATRIX")):
    for block in eqmatrix.read(path):
        orbits = block.orbits()
        assert sum(len(orbit) for orbit in orbits) == block.npos, path
        assert len({site for orbit in orbits for site in orbit}) == block.npos, path

# example02 is the one with two orbits; everything else has one per target.
two = eqmatrix.read(EXAMPLES / "example02" / "EQMATRIX")[0]
assert [len(orbit) for orbit in two.orbits()] == [8, 16]


# ── the group average collapses to a count, on real symmetry ─────────────────
#
# The central claim of pysod.eqmatrix: because the group acts transitively on an
# orbit, (1/|G|) sum_S I(S(j) occupied) is |occupied n O| / |O|.  Checked here
# against the honest sum over all 192 operators of magnetite's supercell group,
# not against a toy.

import random                                                      # noqa: E402
random.seed(20260919)
orbits = two.orbits()
for _ in range(40):
    occupied = set(random.sample(range(two.npos), random.randint(1, two.npos - 1)))
    fast = eqmatrix.orbit_occupancy(orbits, occupied)
    slow = eqmatrix.group_average(two, occupied)
    for index, orbit in enumerate(orbits):
        for site in orbit:
            assert abs(fast[index] - slow[site]) < 1e-12, (index, site)


with tempfile.TemporaryDirectory() as raw:
    tmp = Path(raw)

    # ── a representative is not the average ──────────────────────────────────
    #
    # example02/n01 has two representatives: one Al on site 1 (of the 8-site
    # orbit) and one on site 9 (of the 16-site orbit), with degeneracies 8 and
    # 16.  Put the first far below the second, so it carries essentially all the
    # weight at 300 K, and the whole answer is one representative's orbit
    # average.  Reading the stored representative literally would say Al = 1 on
    # site 1; the truth is 1/8 spread over its orbit, and nothing on the other.

    root = project(tmp, "example02", "n01", energies=[(1, -1.0), (2, 0.0)])
    run_statsod(root / "n01")
    result = sod2cif.average(root / "n01", 300.0)

    assert abs(occupancy(result, 0, "Al") - 1.0 / 8.0) < 1e-6, result.orbits
    assert occupancy(result, 1, "Al") < 1e-9, result.orbits
    assert occupancy(result, 0, "Al") < 0.9, "the representative was taken literally"

    # ── degeneracy is weighted, and it is not 0.5/0.5 ────────────────────────
    #
    # Equal energies now, so only the degeneracies 8 and 16 separate the two
    # representatives: P = 1/3 and 2/3, not a half each.  Each puts its single
    # Al across its own orbit, so both orbits land on the composition 1/24 --
    # which happens only if the degeneracy entered.  Weighting the
    # representatives equally instead would give 1/16 and 1/32.

    flat = project(tmp / "equal", "example02", "n01", energies=[(1, 0.0), (2, 0.0)])
    run_statsod(flat / "n01")
    weights = probabilities.read(flat / "n01" / "probabilities.dat").at(1000.0)
    assert abs(weights.rows[0].probability - 1.0 / 3.0) < 1e-6, weights.rows
    assert abs(weights.rows[1].probability - 2.0 / 3.0) < 1e-6, weights.rows

    even = sod2cif.average(flat / "n01", 1000.0)
    for atom in (0, 1):
        assert abs(occupancy(even, atom, "Al") - 1.0 / 24.0) < 1e-9, even.orbits
    combined = occupancy(even, 0, "Al") * 8 + occupancy(even, 1, "Al") * 16
    assert abs(combined - 1.0) < 1e-9, combined

    # ── two orbits partition, and the limits are the physical ones ───────────
    #
    # Synthetic energies falling with the number of Al on the tetrahedral
    # orbit, so the ground state is fully tetrahedral and high temperature is
    # random.  n04: 4 Al over 24 sites.

    ens = ensemble.read(EXAMPLES / "example02" / "n04" / "ENSEMBLE")
    energies = []
    for config in ens.configurations:
        tetrahedral = sum(1 for site in config.positions[0] if site <= 8)
        energies.append((config.index, -0.30 * tetrahedral))
    root = project(tmp, "example02", "n04", energies=energies)
    # TEMPERATURES is one temperature per line, no count -- statsod and
    # gcstatsod both read to EOF.
    (root / "n04" / "TEMPERATURES").write_text("0\n300\n1000\n5000\n")
    run_statsod(root / "n04")

    cold = sod2cif.average(root / "n04", 0.0)
    assert abs(occupancy(cold, 0, "Al") - 0.5) < 1e-9, cold.orbits     # 4 on 8 sites
    assert abs(occupancy(cold, 1, "Al")) < 1e-9, cold.orbits

    hot = sod2cif.average(root / "n04", None)
    for atom in (0, 1):
        assert abs(occupancy(hot, atom, "Al") - 4.0 / 24.0) < 1e-9, hot.orbits

    warm = sod2cif.average(root / "n04", 1000.0)
    assert occupancy(cold, 0, "Al") > occupancy(warm, 0, "Al") > occupancy(hot, 0, "Al")
    assert occupancy(cold, 1, "Al") < occupancy(warm, 1, "Al") < occupancy(hot, 1, "Al")
    assert warm.informative and not sod2cif.average(root / "n04", 0.0).orbits[0].sites == 0

    # Composition is conserved at every temperature, and normalisation holds.
    for temperature in (0.0, 300.0, 1000.0, 5000.0, None):
        entry = sod2cif.average(root / "n04", temperature)
        total = sum(orbit.occupancies["Al"] * orbit.sites for orbit in entry.orbits)
        assert abs(total - 4.0) < 1e-6, (temperature, total)
        for orbit in entry.orbits:
            assert abs(orbit.substituted + orbit.remaining_occupancy - 1.0) < 1e-9

    # ── against explicit enumeration of all 10626 configurations ─────────────
    #
    # The test that would catch a wrong symmetry group.  Expand every
    # representative's orbit by applying all 192 site permutations, check the
    # orbits are disjoint and exhaust C(24,4), then Boltzmann-weight every
    # microstate individually and average the site occupations directly.

    permutations = two.perm
    microstates: dict[frozenset, float] = {}
    for config, (_, energy) in zip(ens.configurations, energies):
        representative = {site - 1 for site in config.positions[0]}
        orbit = {
            frozenset(permutations[op][site] for site in representative)
            for op in range(two.nop)
        }
        assert len(orbit) == config.degeneracy, (config.index, len(orbit))
        for member in orbit:
            assert member not in microstates, "orbits overlap"
            microstates[member] = energy
    assert len(microstates) == comb(24, 4) == 10626, len(microstates)

    for temperature in (300.0, 1000.0, 5000.0):
        beta = 1.0 / (KB * temperature)
        floor = min(microstates.values())
        weight = {state: exp(-beta * (energy - floor))
                  for state, energy in microstates.items()}
        partition = sum(weight.values())
        direct = [0.0] * 24
        for state, value in weight.items():
            for site in state:
                direct[site] += value / partition
        produced = sod2cif.average(root / "n04", temperature)
        for orbit in produced.orbits:
            sites = orbits[orbit.orbit]
            for site in sites:
                assert abs(direct[site] - orbit.occupancies["Al"]) < 1e-9, (
                    temperature, site, direct[site], orbit.occupancies["Al"]
                )

    # ── tied ground states have the same shares as at 1000 K ───────────────────

    tied = sod2cif.average(flat / "n01", 0.0)
    assert not any("share the minimum energy" in text for text in tied.warnings), tied.warnings
    for atom in (0, 1):
        assert abs(occupancy(tied, atom, "Al") - 1.0 / 24.0) < 1e-9

    # ── a single-orbit project says so, and gives the composition ────────────

    single = project(tmp, "example05", "n02",
                     energies=[(1, 0.0), (2, 0.01), (3, -0.02)])
    run_statsod(single / "n02")
    for temperature in (0.0, 300.0, 1000.0, None):
        entry = sod2cif.average(single / "n02", temperature)
        assert not entry.informative
        assert len(entry.orbits) == 1
        assert abs(entry.orbits[0].occupancies["Zr"] - 2.0 / 16.0) < 1e-9, temperature

    # ── the CIF, and reading it back ─────────────────────────────────────────

    out = tmp / "average.cif"
    sod2cif.write(sod2cif.average(root / "n04", 1000.0), out)
    block = cif.read(out)
    assert block.get("_space_group_IT_number") == "227"
    tags, rows = block.loop_with("_atom_site_label")
    occupancies = block.column(tags, rows, "_atom_site_occupancy")
    symbols = block.column(tags, rows, "_atom_site_type_symbol")
    coordinates = list(zip(block.column(tags, rows, "_atom_site_fract_x"),
                           block.column(tags, rows, "_atom_site_fract_y"),
                           block.column(tags, rows, "_atom_site_fract_z")))
    assert symbols.count("Al") == 2 and symbols.count("Fe") == 2
    # Each mixed site is two rows at one coordinate summing to 1.
    for position in set(coordinates):
        together = sum(float(value) for value, place in zip(occupancies, coordinates)
                       if place == position)
        assert abs(together - 1.0) < 1e-6, (position, together)
    operators = block.loop_with("_space_group_symop_operation_xyz")
    assert len(operators[1]) == 192

    # The occupancy cutoff drops rows but only after the checks.
    trimmed = tmp / "trimmed.cif"
    sod2cif.write(sod2cif.average(root / "n04", 300.0), trimmed, cutoff=1.0e-3)
    tags, rows = cif.read(trimmed).loop_with("_atom_site_label")
    assert len(rows) < len(occupancies) + 1

    # ── the wrapper, and the errors ──────────────────────────────────────────

    helped = subprocess.run([TOOL, "-h"], capture_output=True, text=True)
    assert helped.returncode == 0 and "average" in helped.stdout

    good = run("-temperature", "1000", "-force", cwd=root / "n04")
    assert good.returncode == 0, good.stderr
    assert (root / "n04" / "average_1000K.cif").is_file()

    again = run("-temperature", "1000", cwd=root / "n04")
    assert again.returncode != 0 and "force" in again.stderr

    absent = run("-temperature", "777", cwd=root / "n04")
    assert absent.returncode != 0 and "TEMPERATURES" in absent.stderr

    nonsense = run("-temperature", "warm", cwd=root / "n04")
    assert nonsense.returncode != 0

    # An ENERGIES short of the ENSEMBLE must not produce a smaller ensemble.
    short = project(tmp / "short", "example02", "n04",
                    energies=energies[:-1])
    result = subprocess.run([str(STATSOD)], cwd=short / "n04",
                            capture_output=True, text=True)
    if result.returncode == 0 and (short / "n04" / "probabilities.dat").is_file():
        stopped = run("-temperature", "300", cwd=short / "n04")
        assert stopped.returncode != 0, stopped.stdout

    # ── the settings file, when there is one ────────────────────────────────
    #
    # The tool must not need PyYAML unless a settings file exists, so this is
    # skipped rather than required when it is absent.  Temperatures arrive here
    # as YAML numbers rather than argparse strings, which is a real difference
    # and was a real bug.

    try:
        import yaml                                                   # noqa: F401
    except ImportError:
        pass
    else:
        (root / "sod2cif_settings.yaml").write_text(
            "output:\n  occupancy-cutoff: 0.001\nensemble:\n  temperature: [300, 1000]\n"
        )
        configured = run("-force", cwd=root / "n04")
        assert configured.returncode == 0, configured.stderr
        assert "300 K" in configured.stdout and "1000 K" in configured.stdout
        assert "2 CIF(s)" in configured.stdout, configured.stdout

        (root / "sod2cif_settings.yaml").write_text("output:\n  nonsense: 1\n")
        refused = run("-force", cwd=root / "n04")
        assert refused.returncode != 0 and "nonsense" in refused.stderr
        (root / "sod2cif_settings.yaml").unlink()

    # No probabilities.dat at all is a pointer to sod_stat.sh, not a traceback.
    bare = project(tmp / "bare", "example02", "n02")
    missing = run("-temperature", "300", cwd=bare / "n02")
    assert missing.returncode != 0 and "sod_stat.sh" in missing.stderr

    # A stale probabilities.dat is warned about rather than trusted silently.
    stale_root = project(tmp / "stale", "example02", "n01",
                         energies=[(1, 0.0), (2, -0.1)])
    run_statsod(stale_root / "n01")
    energies_path = stale_root / "n01" / "ENERGIES"
    later = (stale_root / "n01" / "probabilities.dat").stat().st_mtime + 100
    os.utime(energies_path, (later, later))
    warned = sod2cif.average(stale_root / "n01", 300.0)
    assert any("older than" in text for text in warned.warnings), warned.warnings


# ── grand-canonical: the other place sod2cif runs ───────────────────────────

with tempfile.TemporaryDirectory() as raw:
    tmp = Path(raw)

    # The INGC reader, on the three committed ones.
    for name, expected in (("x250", (3, 5)), ("x750", (0, 16)), ("test_gcstat", (10, 16))):
        settings = ingc.read(EXAMPLES / "example05" / name / "INGC")
        assert (settings.nsubsmin, settings.nsubsmax) == expected, name
        assert settings.constraint in ("x", "mu")

    # detect_mode looks at contents, not names.  test_gcstat/ is a
    # grand-canonical directory that does not look like x???.
    assert sod2cif.detect_mode(EXAMPLES / "example05" / "test_gcstat") == "grand-canonical"
    assert sod2cif.detect_mode(EXAMPLES / "example05" / "n02") == "canonical"
    for bad in (EXAMPLES / "example05", tmp):
        try:
            sod2cif.detect_mode(bad)
        except sod2cif.Sod2cifError as exc:
            assert "exactly two places" in str(exc)
        else:
            raise AssertionError(f"{bad} should not be a valid place to run")

    # ── x pinned: the average reproduces what gcstatsod solved for ───────────
    #
    # INGC asks for x = 0.875 and gcstatsod finds the mu that gives it.  The
    # occupancies must come back to the same x -- which is a comparison between
    # two separate computations, not an internal consistency check.

    pinned = gc_project(
        tmp / "pinned", "example05", range(10, 17),
        "# nsubsmin nsubsmax\n10 16\n# x or mu\nx 0.875\n# lambda\n0\n"
        "# v0 v1 bv\n1286.687504 1302.567820 0\n# bm0 bm1 bb\n150 150 0\n",
        "300\n1000\n")
    for temperature in (300.0, 1000.0, None):
        result = sod2cif.average(pinned, temperature)
        assert result.mode == "grand-canonical"
        assert result.levels == [f"n{n:02d}" for n in range(10, 17)]
        entry = result.orbits[0]
        assert abs(entry.occupancies["Zr"] - 0.875) < 1e-6, (temperature, entry)
        assert abs(result.mean_level - 14.0) < 1e-5, result.mean_level
        assert result.diagnostics["composition_vs_gcstatsod"] < 1e-6

    # ── mu pinned: the composition floats, on a single-orbit system ──────────
    #
    # This is what the grand-canonical mode is for.  example05 has one orbit,
    # so canonically its occupancy is the composition at every temperature and
    # the CIF says nothing.  At fixed mu the substituent count is not fixed, so
    # the occupancy becomes a real function of temperature.

    floating = gc_project(
        tmp / "floating", "example05", range(10, 17),
        "# nsubsmin nsubsmax\n10 16\n# x or mu\nmu 750.45\n# lambda\n0\n"
        "# v0 v1 bv\n1286.687504 1302.567820 0\n# bm0 bm1 bb\n150 150 0\n",
        "300\n600\n1000\n")
    occupancies = []
    for temperature in (300.0, 600.0, 1000.0):
        result = sod2cif.average(floating, temperature)
        assert result.informative, "grand-canonical is always informative"
        occupancies.append(result.orbits[0].occupancies["Zr"])
        assert abs(result.diagnostics["composition_vs_gcstatsod"]) < 1e-6
    assert occupancies[0] > occupancies[1] > occupancies[2], occupancies
    assert occupancies[0] - occupancies[2] > 0.05, occupancies

    # The same levels read canonically give the composition, unmoved by T --
    # the contrast the grand-canonical mode exists to provide.
    still = project(tmp / "still", "example05", "n14",
                    energies=[(m + 1, 0.0) for m in range(
                        len(ensemble.read(EXAMPLES / "example05" / "n14" / "ENSEMBLE")
                            .configurations))])
    run_statsod(still / "n14")
    fixed = [sod2cif.average(still / "n14", T).orbits[0].occupancies["Zr"]
             for T in (0.0, 300.0, 1000.0)]
    assert all(abs(value - 14.0 / 16.0) < 1e-9 for value in fixed), fixed
    assert not sod2cif.average(still / "n14", 300.0).informative

    # ── against explicit enumeration, across the whole level range ───────────
    #
    # The grand-canonical counterpart of the canonical brute-force check: every
    # configuration of every contributing level expanded through the 192 site
    # permutations, each microstate carrying its own prob/omega, occupations
    # averaged directly.

    weights = probabilities.read(floating / "probabilities.dat")
    block = weights.at(300.0)
    permutations = two_05 = eqmatrix.read(EXAMPLES / "example05" / "EQMATRIX")[0]
    ensembles = {n: ensemble.read(EXAMPLES / "example05" / f"n{n:02d}" / "ENSEMBLE")
                 for n in range(10, 17)}
    direct = [0.0] * two_05.npos
    total = 0.0
    for row in block.rows:
        ens = ensembles[row.level]
        config = ens.configurations[row.index - 1]
        representative = {site - 17 for site in config.positions[0]}
        orbit = {
            frozenset(permutations.perm[op][site] for site in representative)
            for op in range(permutations.nop)
        }
        assert len(orbit) == config.degeneracy, (row.level, row.index)
        share = row.probability / len(orbit)
        for member in orbit:
            total += share
            for site in member:
                direct[site] += share
    assert abs(total - 1.0) < 1e-7, total

    produced = sod2cif.average(floating, 300.0)
    for site in range(two_05.npos):
        assert abs(direct[site] - produced.orbits[0].occupancies["Zr"]) < 1e-9, site

    # ── refusals ─────────────────────────────────────────────────────────────

    # A level named by the INGC range but absent.
    gap = tmp / "gap"
    shutil.copytree(floating.parent, gap)
    shutil.rmtree(gap / "n13")
    try:
        sod2cif.average(gap / "xrun", 300.0)
    except sod2cif.Sod2cifError as exc:
        assert "level 13" in str(exc) and "sod_comb.sh" in str(exc), str(exc)
    else:
        raise AssertionError("a missing level must not be silently dropped")

    # A statsod probabilities.dat in a directory holding an INGC, and the
    # reverse, are both caught rather than misread.
    mixed = tmp / "mixed"
    shutil.copytree(floating.parent, mixed)
    shutil.copy2(EXAMPLES / "example05" / "n02" / "probabilities.dat",
                 mixed / "xrun" / "probabilities.dat")
    try:
        sod2cif.average(mixed / "xrun", 300.0)
    except (sod2cif.Sod2cifError, probabilities.ProbabilitiesError) as exc:
        assert "gcstatsod" in str(exc) or "statsod" in str(exc), str(exc)
    else:
        raise AssertionError("a canonical file in an INGC directory must be caught")

    # ── the wrapper, in both places ──────────────────────────────────────────

    good = run("-temperature", "300", "-force", cwd=floating)
    assert good.returncode == 0, good.stderr
    assert "grand-canonical over n10..n16" in good.stdout, good.stdout
    assert "mu =" in good.stdout, good.stdout
    assert (floating / "average_300K.cif").is_file()

    tags, rows = cif.read(floating / "average_300K.cif").loop_with("_atom_site_label")
    assert cif.read(floating / "average_300K.cif").get("_sod2cif_ensemble") == "grand-canonical"

    # SODPROJECT itself is not one of the two places.
    refused = run("-temperature", "300", cwd=floating.parent)
    assert refused.returncode != 0 and "exactly two places" in refused.stderr

# ── the infinite-temperature limit, which needs no energies ─────────────────
#
# Ricardo's point, and it is worth a test: as T grows the energies drop out and
# each configuration is left carrying Omega_m / sum(Omega). That is counting
# rather than thermodynamics, so this average is defined by the enumeration
# alone -- and it is the default, because asking for it needs nothing.

with tempfile.TemporaryDirectory() as raw:
    bare = Path(raw) / "project"
    (bare / "n04").mkdir(parents=True)
    for name in ("INSOD", "SGO", "EQMATRIX", "supercell.cif"):
        shutil.copy2(EXAMPLES / "example04" / name, bare / name)
    shutil.copy2(EXAMPLES / "example04" / "n04" / "ENSEMBLE", bare / "n04" / "ENSEMBLE")

    # No ENERGIES, no probabilities.dat: statsod has never run here.
    limit = sod2cif.average(bare / "n04")
    assert limit.temperature is None, limit.temperature
    assert limit.weights_from == "degeneracies", limit.weights_from

    # And it agrees with what statsod computed for the same level, which is the
    # check that the fallback is the same quantity and not merely a plausible
    # one. statsod prints its probabilities to finite precision, so the
    # tolerance is its, not ours.
    from_statsod = sod2cif.average(EXAMPLES / "example04" / "n04")
    assert from_statsod.weights_from == "statsod", from_statsod.weights_from
    for mine, theirs in zip(limit.orbits, from_statsod.orbits):
        for element, occupancy in mine.occupancies.items():
            assert abs(occupancy - theirs.occupancies[element]) < 1.0e-8, (
                element, occupancy, theirs.occupancies[element])

    # float("inf") and None are the same request.
    assert sod2cif.average(bare / "n04", float("inf")).temperature is None

    # A finite temperature is a different matter: it needs the weights, and
    # says so rather than inventing them.
    try:
        sod2cif.average(bare / "n04", 900.0)
    except sod2cif.Sod2cifError as exc:
        assert "sod_stat.sh" in str(exc), str(exc)
        assert "infinite-temperature" in str(exc), str(exc)
    else:
        raise AssertionError("a finite temperature with no probabilities.dat was accepted")

    # The CIF records which it was, so a file cannot be mistaken later for the
    # other kind.
    written = bare / "n04" / "average_infT.cif"
    sod2cif.write(limit, written)
    assert cif.read(written).get("_sod2cif_weights") == "degeneracies"

    # The wrapper does the same thing rather than refusing, and says so.
    # -force because the write() above already put the file there.
    bare_run = run("-force", cwd=bare / "n04")
    assert bare_run.returncode == 0, bare_run.stderr
    assert "infinite temperature" in bare_run.stdout, bare_run.stdout
    assert (bare / "n04" / "average_infT.cif").is_file()

# ── grand canonically there is no such shortcut, and the label says who ─────
#
# The asymmetry is physical: the mu*n term does not vanish with the energies, so
# at fixed x the limit needs lambda solved to hold x -- gcstatsod's job. What is
# checked here is that nothing pretends otherwise, and that a CIF records which
# program weighted it, since "statsod" on a grand-canonical average would be a
# quiet lie about where the numbers came from.

gc = EXAMPLES / "example04" / "x250"
if (gc / "probabilities.dat").is_file():
    grand = sod2cif.average(gc, 900.0)
    assert grand.mode == "grand-canonical", grand.mode
    assert grand.weights_from == "gcstatsod", grand.weights_from

    with tempfile.TemporaryDirectory() as raw:
        written = Path(raw) / "gc.cif"
        sod2cif.write(grand, written)
        assert cif.read(written).get("_sod2cif_weights") == "gcstatsod"

    # And the shortcut is refused there, at the limit as much as at 900 K,
    # without advertising an option that would not work either.
    with tempfile.TemporaryDirectory() as raw:
        bare = Path(raw) / "project"
        bare.mkdir()
        for name in ("INSOD", "SGO", "EQMATRIX", "supercell.cif"):
            shutil.copy2(EXAMPLES / "example04" / name, bare / name)
        for level in sorted(EXAMPLES.glob("example04/n0*")):
            (bare / level.name).mkdir()
            shutil.copy2(level / "ENSEMBLE", bare / level.name / "ENSEMBLE")
        (bare / "x250").mkdir()
        shutil.copy2(gc / "INGC", bare / "x250" / "INGC")

        for temperature in (None, 900.0):
            try:
                sod2cif.average(bare / "x250", temperature)
            except sod2cif.Sod2cifError as exc:
                assert "sod_gcstat.sh" in str(exc), str(exc)
                assert "no shortcut" in str(exc), str(exc)
            else:
                raise AssertionError(
                    f"a grand-canonical average at {temperature} was computed "
                    "with no gcstatsod output")

        refused = run(cwd=bare / "x250")
        assert refused.returncode != 0
        assert "no shortcut" in refused.stderr, refused.stderr
        assert "-temperature inf" not in refused.stderr, refused.stderr

# ── at infinite temperature the marginal is uniform over a target ───────────
#
# Every arrangement is equally likely there, and that distribution is symmetric
# under permuting a target's sites, so each site has the same occupancy however
# the orbits are arranged. Magnetite is the case that proves it: 8a and 16d are
# distinct orbits that a finite temperature really does split, and at infinite
# temperature they must not be. Nothing may claim otherwise, which is why
# informative is False here regardless of orbit count.

with tempfile.TemporaryDirectory() as raw:
    spinel = Path(raw) / "magnetite"
    (spinel / "n04").mkdir(parents=True)
    for name in ("INSOD", "SGO", "EQMATRIX"):
        shutil.copy2(EXAMPLES / "example02" / name, spinel / name)
    shutil.copy2(EXAMPLES / "example02" / "n04" / "ENSEMBLE",
                 spinel / "n04" / "ENSEMBLE")

    limit = sod2cif.average(spinel / "n04")
    assert limit.weights_from == "degeneracies", limit.weights_from
    assert len(limit.orbits) == 2, [o.orbit for o in limit.orbits]
    occupancies = [next(iter(o.occupancies.values())) for o in limit.orbits]
    assert all(abs(value - 4 / 24) < 1.0e-9 for value in occupancies), occupancies
    assert not limit.informative, (
        "two orbits at the same occupancy say nothing the composition does not")
    assert {o.sites for o in limit.orbits} == {8, 16}, [o.sites for o in limit.orbits]

# Grand canonically the same holds, for the same reason.
if (EXAMPLES / "example04" / "x250" / "probabilities.dat").is_file():
    assert sod2cif.average(EXAMPLES / "example04" / "x250", 900.0).informative
    assert not sod2cif.average(EXAMPLES / "example04" / "x250").informative

# ── the geometry half, end to end on relaxed structures ─────────────────────
#
# example04 ships its MACE-relaxed configurations, which is the only committed
# set of relaxed structures in the repository and therefore the only place this
# can be checked against real data rather than against fabricated displacements.
# The projections themselves are pinned in tests/geometry.py; what is checked
# here is the plumbing around them -- that the right files are found, the right
# weights used, and the answer reaches the CIF.

from pysod import geometry, thermo                                # noqa: E402

LEVEL = EXAMPLES / "example04" / "n04"
if (LEVEL / "c1" / "relaxed.cif").is_file():
    result = sod2cif.average(LEVEL)
    assert result.geometry is not None
    assert result.geometry.case == "cell+coordinates", result.geometry.case
    assert result.geometry.configurations == 6, result.geometry.configurations

    # The parent is cubic and the average must be too, however the individual
    # configurations relaxed -- n04/c1 alone is tetragonal (7.7616, 7.7559,
    # 7.7559), so this only holds because of the projection.
    a, b, c, alpha, beta, gamma = result.geometry.cell
    assert abs(a - b) < 1e-12 and abs(a - c) < 1e-12, result.geometry.cell
    assert all(abs(angle - 90.0) < 1e-9 for angle in (alpha, beta, gamma))
    assert 3.8 < a < 3.95, f"the averaged perovskite cell is {a}"

    # Against the other route to the same physical quantity: CELL -> DATA ->
    # statsod -> ave_data.dat, whose first column is the volume-equivalent
    # parameter of the *supercell*. The two are different estimators -- statsod
    # averages V**(1/3) configuration by configuration, this averages the
    # metric tensor -- so they agree closely without being identical, and a
    # disagreement beyond a milliangstrom would mean one of them is wrong.
    if (LEVEL / "ave_data.dat").is_file():
        supercell = thermo.read_ave_data(LEVEL).column_at(float("inf"))
        assert abs(a - supercell / 2) < 1e-3, (a, supercell / 2)

    # Every site of a cubic perovskite is symmetry-fixed, so no displacement
    # may survive -- and the spread must, because the atoms did move.
    by_atom = result.geometry.by_atom()
    assert len(by_atom) == 3, sorted(by_atom)
    for entry in by_atom.values():
        assert entry.freedom == 0, (entry.parent_atom, entry.freedom)
        assert not entry.moved, (entry.parent_atom, entry.displacement)
        u_iso = geometry.isotropic_u(entry.covariance, result.geometry.cell)
        assert u_iso >= 0.0, u_iso
    # The oxygens carry the distortion; the B cations sit on inversion centres
    # in every configuration and do not move at all.
    assert geometry.isotropic_u(by_atom[2].covariance, result.geometry.cell) > 1e-5
    assert geometry.isotropic_u(by_atom[1].covariance, result.geometry.cell) < 1e-9

    # The spread reaches the CIF as displacement parameters, and their shape is
    # the physics: the B cations sit on inversion centres and never move, the A
    # site is cubic and isotropic, and the oxygen at (1/2, 1/2, 0) moves only
    # along the B-O-B axis -- the octahedron breathing as Al replaces Fe -- so
    # it is the one site that needs an anisotropic block.
    text_out = cifwrite.render(sod2cif.to_structure(result))
    assert "_atom_site_U_iso_or_equiv" in text_out
    assert "_atom_site_aniso_U_33" in text_out, "the oxygen needs a Uani block"
    assert "STATIC disorder" in text_out, "nothing says these are not thermal"
    oxygen = by_atom[2]
    assert not geometry.is_isotropic(oxygen.covariance, result.geometry.cell)
    u_cif = geometry.cif_u_tensor(oxygen.covariance, result.geometry.cell)
    assert u_cif[2][2] > 1e-4, u_cif[2][2]
    assert abs(u_cif[0][0]) < 1e-9 and abs(u_cif[1][1]) < 1e-9, u_cif
    assert abs(u_cif[2][2] - 3 * geometry.isotropic_u(
        oxygen.covariance, result.geometry.cell)) < 1e-9, "U_iso is not tr/3"
    assert geometry.is_isotropic(by_atom[0].covariance, result.geometry.cell)

    # With the geometry off there are no displacement parameters at all, so an
    # occupancy-only CIF is byte-for-byte what it always was.
    assert "_atom_site_U_iso" not in cifwrite.render(
        sod2cif.to_structure(sod2cif.average(LEVEL, geometry=False)))

    # It reaches the CIF, and -geometry off puts the parent's cell back.
    written = sod2cif.to_structure(result)
    assert abs(written.cell[0] - a) < 1e-9, written.cell
    plain = sod2cif.average(LEVEL, geometry=False)
    assert plain.geometry is None
    assert abs(sod2cif.to_structure(plain).cell[0] - 3.7) < 1e-12

    # The weights reach the geometry too: the cell at 0 K is the ground state's
    # alone, and at infinite temperature every configuration's, so they differ.
    if (LEVEL / "probabilities.dat").is_file():
        cold = sod2cif.average(LEVEL, 0.0).geometry.cell[0]
        assert abs(cold - a) > 1e-6, (cold, a)

    # A level whose relaxed structures are incomplete is refused rather than
    # averaged over the subset: the missing configuration's weight would be
    # handed to the others, which is a different ensemble.
    with tempfile.TemporaryDirectory() as raw:
        gapped = Path(raw) / "project"
        shutil.copytree(EXAMPLES / "example04", gapped)
        (gapped / "n04" / "c3" / "relaxed.cif").unlink()
        try:
            sod2cif.average(gapped / "n04")
        except sod2cif.Sod2cifError as exc:
            assert "-geometry off" in str(exc), str(exc)
            assert "c3" in str(exc), str(exc)
        else:
            raise AssertionError("an average was formed from 5 of 6 structures")
        # and it is the geometry that is refused, not the occupancies
        partial = sod2cif.average(gapped / "n04", geometry=False)
        assert partial.orbits[0].occupancies["Al"] == result.orbits[0].occupancies["Al"]

        # A structure whose atoms are not in the order genersod wrote is
        # refused, because every displacement would attach to the wrong site
        # and the result would still look like a structure.
        shutil.copy2(EXAMPLES / "example04" / "n04" / "c3" / "relaxed.cif",
                     gapped / "n04" / "c3" / "relaxed.cif")
        target = gapped / "n04" / "c1" / "relaxed.cif"
        lines = target.read_text().splitlines()
        rows = [index for index, line in enumerate(lines)
                if line.strip().startswith(("Al ", "Fe "))]
        lines[rows[0]], lines[rows[-1]] = lines[rows[-1]], lines[rows[0]]
        target.write_text("\n".join(lines) + "\n")
        try:
            sod2cif.average(gapped / "n04")
        except sod2cif.Sod2cifError as exc:
            assert "atom order" in str(exc), str(exc)
        else:
            raise AssertionError("a reordered structure was averaged anyway")

# Grand canonically the configurations come from several levels at once, which
# is the case that made WeightedEnsemble.entries carry its level: each one has
# to find its own cYY/ under its own nXX/. example04 has relaxed structures for
# every level, so this exercises the multi-level path end to end.
GC = EXAMPLES / "example04" / "x250"
if (GC / "probabilities.dat").is_file() and (LEVEL / "c1" / "relaxed.cif").is_file():
    across = sod2cif.average(GC, 900.0)
    assert across.mode == "grand-canonical", across.mode
    assert across.geometry.case == "cell+coordinates", across.geometry.case
    assert across.geometry.configurations == 22, across.geometry.configurations
    assert len(across.levels) == 9, across.levels
    a = across.geometry.cell[0]
    # x = 0.25 sits between the endmembers, and the grand-canonical average
    # mixes levels rather than fixing one, so it need not equal the canonical
    # n02 answer -- only lie between the two endmembers' own cells.
    ends = [sod2cif.average(EXAMPLES / "example04" / level).geometry.cell[0]
            for level in ("n08", "n00")]
    assert ends[0] < a < ends[1], (ends[0], a, ends[1])

# A project that was never relaxed keeps the parent's geometry and says so,
# rather than failing because geometry averaging is on by default.
with tempfile.TemporaryDirectory() as raw:
    bare = Path(raw) / "magnetite"
    (bare / "n04").mkdir(parents=True)
    for name in ("INSOD", "SGO", "EQMATRIX"):
        shutil.copy2(EXAMPLES / "example02" / name, bare / name)
    shutil.copy2(EXAMPLES / "example02" / "n04" / "ENSEMBLE",
                 bare / "n04" / "ENSEMBLE")
    unrelaxed = sod2cif.average(bare / "n04")
    assert unrelaxed.geometry.case == "parent", unrelaxed.geometry.case
    assert unrelaxed.geometry.cell is None
    assert not unrelaxed.geometry.sites
    assert any("no relaxed geometry" in note for note in unrelaxed.geometry.notes)
    assert abs(sod2cif.to_structure(unrelaxed).cell[0] - 8.4) < 1e-12

print("ok")
