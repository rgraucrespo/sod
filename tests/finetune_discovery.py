"""Finding DFT reference data in a SOD tree, and refusing what is not usable.

A SOD tree that has been through confselect and a calculator is *partial* by
design: most cYY/ directories hold no DFT at all.  Discovery therefore has to
tell three states apart -- nothing there, there but unfinished, and complete --
and it must never treat an unfinished relaxation's last frame as a relaxed
structure, because the configuration-ranking metric is computed at exactly that
geometry.

The fixture is built here rather than shipped: ASE trajectories with fabricated
energies and forces exercise every path without VASP, a GPU, or a MACE model.
"""
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.calculators.singlepoint import SinglePointCalculator
from ase.io import write

sys.path.insert(0, sys.argv[1])
from pysod.mace.finetune import data as D  # noqa: E402
from pysod.paths import SodLayoutError  # noqa: E402


def check(condition, message):
    if not condition:
        raise SystemExit(f"FAIL: {message}")


def trajectory(seed, n=6):
    rng = np.random.default_rng(seed)
    base = np.array([[0.0, 0, 0], [2.1, 0, 0], [0, 2.1, 0], [0, 0, 2.1]])
    out = []
    for step in range(n):
        atoms = Atoms("Li2Na2",
                      positions=base + rng.normal(0, 0.2 / (step + 1), base.shape),
                      cell=np.eye(3) * 6.0, pbc=True)
        atoms.calc = SinglePointCalculator(
            atoms, energy=-10.0 - 0.1 * seed - 0.05 * step,
            forces=rng.normal(0, 0.4 / (step + 1), base.shape),
            stress=rng.normal(0, 0.01, 6))
        out.append(atoms)
    return out


root = Path(tempfile.mkdtemp(prefix="sod_finetune_test_"))
try:
    level = root / "n01"
    level.mkdir(parents=True)
    (root / "INSOD").write_text("# toy\n0\n")
    (root / "SGO").write_text("1\n")
    (level / "ENSEMBLE").write_text(
        "Enumerated ensemble: 6 configurations; sum_degeneracies = 12\n"
        "4 1 sites -> 2 Li 2 Na\n"
        "# Configuration  Degeneracy  Li_positions\n"
        "1  2  1 2\n2  2  1 3\n3  2  1 4\n4  2  2 3\n5  2  2 4\n6  2  3 4\n")

    # c01..c03: complete trajectories.  c04: none at all.  c05: a truncated
    # OUTCAR, which is what a walltime kill leaves behind.
    for index in (1, 2, 3):
        directory = level / f"c{index:02d}"
        directory.mkdir()
        write(directory / "traj.extxyz", trajectory(index))
        # the input structure genersod wrote: must never be read as a trajectory
        write(directory / "configuration.cif", trajectory(index)[-1])
    (level / "c04").mkdir()
    truncated = level / "c05"
    truncated.mkdir()
    (truncated / "OUTCAR").write_text(
        " vasp.6.4.0\n POSITION   TOTAL-FORCE (eV/Angst)\n 0.0 0.0 0.0  0.0 0.0 0.0\n")

    # ── the three states ──────────────────────────────────────────────────────
    tree = D.discover(root, [level])
    found = sorted(c.rel for c in tree.configurations)
    check(found == ["n01/c01", "n01/c02", "n01/c03"],
          f"discovery found {found}")
    check(all(c.source == "traj.extxyz" for c in tree.configurations),
          "an input structure file was picked up as a trajectory")
    missing = tree.missing.get("n01", [])
    check(any(name.startswith("c04") for name in missing), "c04 not reported missing")
    check(any(name.startswith("c05") and "finish" in name for name in missing),
          f"the truncated OUTCAR was not reported as unfinished: {missing}")
    check(tree.enumerated.get("n01") == 6,
          "the ENSEMBLE configuration count was not read")
    check("6 enumerated" in D.summarise(tree),
          "the summary does not say how much of the level is calculated")

    # An unfinished run is readmitted on request, and marked -- so its endpoint
    # can be kept out of the ranking metric downstream.
    kept = D.discover(root, [level], allow_incomplete=True)
    check(len(kept.configurations) == 4,
          f"-allowincomplete kept {len(kept.configurations)} configurations")
    unfinished = [c for c in kept.configurations if not c.complete]
    check([c.rel for c in unfinished] == ["n01/c05"],
          f"the wrong configuration was marked unfinished: {unfinished}")
    check(kept.incomplete == unfinished, "SODTree.incomplete disagrees")

    # A complete VASP output is recognised by its own end marker.
    complete = level / "c06"
    complete.mkdir()
    (complete / "OUTCAR").write_text(
        " vasp.6.4.0\n POSITION\n General timing and accounting information\n")
    check(D.is_complete(complete, "OUTCAR"), "a finished OUTCAR was called truncated")
    check(not D.is_complete(truncated, "OUTCAR"), "a truncated OUTCAR was accepted")
    shutil.rmtree(complete)

    # ── -source names the file explicitly ─────────────────────────────────────
    named = D.discover(root, [level], source="traj.extxyz")
    check(len(named.configurations) == 3, "-source traj.extxyz found the wrong count")
    none = D.discover(root, [level], source="vasprun.xml")
    check(not none.configurations, "-source vasprun.xml found something that is absent")

    # ── -configs restricts, and says what it could not find ───────────────────
    selection = root / "CONFSELECT"
    selection.write_text("# chosen by sod_mace_confselect.sh\n"
                         "n01/c01\nn01/c03   # a trailing comment\n"
                         "n01/c99\n")
    wanted = D.read_config_list(selection)
    check(wanted == {"n01/c01", "n01/c03", "n01/c99"},
          f"the CONFSELECT file parsed to {wanted}")
    restricted = D.discover(root, [level], configs=wanted)
    check(sorted(c.rel for c in restricted.configurations) == ["n01/c01", "n01/c03"],
          "-configs did not restrict the set")
    check(any("c99" in name and "not in the tree" in name
              for name in restricted.missing.get("n01", [])),
          "a selected configuration that is absent was not reported")

    # Zero padding must not cause a miss: the dirs here are cYY, but a list may
    # have been written when the level was a different size, or typed from the
    # bare indices sod_gener.sh -choose takes.
    padded = root / "PADDED"
    padded.write_text("n01/c0001\nn01/c3\n")
    loose = D.discover(root, [level], configs=D.read_config_list(padded))
    check(sorted(c.rel for c in loose.configurations) == ["n01/c01", "n01/c03"],
          f"padding-insensitive matching failed: "
          f"{[c.rel for c in loose.configurations]}")
    check(not loose.missing.get("n01"),
          f"a matched configuration was reported missing: {loose.missing}")

    bad = root / "BAD"
    bad.write_text("c01\n")
    try:
        D.read_config_list(bad)
    except SodLayoutError:
        pass
    else:
        raise SystemExit("FAIL: a config list without nXX/ prefixes was accepted")
    try:
        D.read_config_list(root / "NOSUCHFILE")
    except SodLayoutError:
        pass
    else:
        raise SystemExit("FAIL: a missing -configs file was accepted")

    # ── frames carry the labels the trainer reads ─────────────────────────────
    config = next(c for c in tree.configurations if c.rel == "n01/c01")
    frames = D.load_frames(config, sample="all")
    check(len(frames) == 6, f"load_frames returned {len(frames)} frames")
    for atoms in frames:
        check("energy" in atoms.info, "a frame reached the trainer with no energy")
        check("forces" in atoms.arrays, "a frame reached the trainer with no forces")
        check("stress" in atoms.info, "a frame reached the trainer with no stress")
    sampled = D.load_frames(config, sample="stride:3")
    check(len(sampled) < len(frames), "sampling was ignored by load_frames")

    span = D.trajectory_span(frames)
    check(span["initial_fmax"] > span["final_fmax"],
          "trajectory_span did not see the forces fall along the relaxation")
    check(span["displacement"] > 0, "trajectory_span reported no movement")

    # An unreadable file is skipped with a count, not an exception: in a tree
    # with jobs still running, something is always mid-write.
    broken = level / "c07"
    broken.mkdir()
    (broken / "traj.extxyz").write_text("this is not a trajectory\n")
    hurt = D.discover(root, [level])
    entry = next(c for c in hurt.configurations if c.rel == "n01/c07")
    check(D.load_frames(entry) == [], "an unreadable trajectory did not return empty")
finally:
    shutil.rmtree(root, ignore_errors=True)

print("ok")
