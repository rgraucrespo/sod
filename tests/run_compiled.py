"""Driving SOD's compiled side from Python: it runs, it reports, it skips.

Three things have to hold for ``pysod.run`` to be usable from a notebook.  The
wrappers have to be found in a built tree; a failure has to *raise* rather than
be discarded, which is the whole reason not to write ``!sod_comb.sh`` in a cell;
and a step already done has to be skipped, because a workflow with DFT in it is
resumed rather than run start to finish.

This drives the real ``sod_comb.sh`` and ``sod_gener.sh`` over a small example,
so it needs a built tree.  It needs no Python stack beyond the standard library.
"""
import pathlib
import shutil
import sys
import tempfile

sys.path.insert(0, sys.argv[1])
from pysod import run  # noqa: E402
from pysod.paths import SodLayoutError  # noqa: E402

ROOT = pathlib.Path(sys.argv[1])
EXAMPLE = ROOT / "examples" / "example01" / "FILER0_mace"

quiet = lambda *_: None  # noqa: E731


def project(directory: pathlib.Path) -> pathlib.Path:
    """A fresh SODPROJECT holding only the two files an enumeration starts from."""
    out = directory / "SODPROJECT"
    out.mkdir()
    for name in ("INSOD", "SGO"):
        shutil.copy2(EXAMPLE / name, out / name)
    return out


# ── the wrappers are found in a built tree ───────────────────────────────────

directory = run.bin_dir()
if not (directory / "sod_comb.sh").is_file():
    raise SystemExit(f"bin_dir() returned {directory}, which holds no sod_comb.sh")
if not all(run.available().values()):
    raise SystemExit(f"a built tree reports missing programs: {run.available()}")

# SOD_BIN wins, and a wrong one is an error naming itself rather than a
# fallback to something that happens to work.
import os  # noqa: E402

os.environ["SOD_BIN"] = str(ROOT / "docs")
try:
    run.bin_dir()
except SodLayoutError as exc:
    if "SOD_BIN" not in str(exc):
        raise SystemExit(f"unhelpful SOD_BIN error: {exc}")
else:
    raise SystemExit("a SOD_BIN with no sod_comb.sh in it was accepted")
os.environ["SOD_BIN"] = str(directory)
if run.bin_dir() != directory:
    raise SystemExit("SOD_BIN was not honoured")
del os.environ["SOD_BIN"]


# ── a failure raises, carrying what was printed ──────────────────────────────

with tempfile.TemporaryDirectory() as raw:
    empty = pathlib.Path(raw)
    try:
        run.run_script("sod_comb.sh", cwd=empty, say=quiet)
    except run.SodRunError as exc:
        if exc.result is None or exc.result.ok:
            raise SystemExit("SodRunError carried no failed result")
        if "SODPROJECT" not in exc.result.output and "INSOD" not in exc.result.output:
            raise SystemExit(f"the wrapper's own message was lost: {exc}")
    else:
        raise SystemExit("running outside a SODPROJECT did not raise")

    # check=False is the escape hatch, and still reports honestly.
    result = run.run_script("sod_comb.sh", cwd=empty, check=False, say=quiet)
    if result.ok or result.returncode == 0:
        raise SystemExit("check=False hid a nonzero exit status")


# ── enumerate, generate, and then do neither again ───────────────────────────

with tempfile.TemporaryDirectory() as raw:
    root = project(pathlib.Path(raw))

    first = run.comb(root, say=quiet)
    if first.skipped or not first.ok:
        raise SystemExit(f"the first enumeration did not run: {first}")
    levels = sorted(p.name for p in root.glob("n*") if (p / "ENSEMBLE").is_file())
    if not levels:
        raise SystemExit("sod_comb.sh wrote no ENSEMBLE")

    again = run.comb(root, say=quiet)
    if again.skipped != "up to date":
        raise SystemExit("an enumeration that was already done ran again")

    # Editing the INSOD makes the ENSEMBLE stale, and staleness is the case
    # that must never be silently reused.
    insod = root / "INSOD"
    insod.write_text(insod.read_text())
    stale = run.comb(root, say=quiet)
    if stale.skipped:
        raise SystemExit("an ENSEMBLE older than its INSOD was treated as current")

    # sod_comb.sh runs the FILER stage itself, so the configuration directories
    # are already there and generating them again is not work to do.
    level = root / levels[0]
    already = run.gener(level, say=quiet)
    if already.skipped != "up to date":
        raise SystemExit("comb already generated the level, and gener redid it")

    for directory in sorted(level.glob("c*")):
        if directory.is_dir():
            shutil.rmtree(directory)
    generated = run.gener(level, say=quiet)
    if generated.skipped or not generated.ok:
        raise SystemExit(f"sod_gener.sh did not run: {generated}")
    made = [d for d in sorted(level.glob("c*")) if d.is_dir()]
    if not made:
        raise SystemExit(f"no cYY/ directories in {level}")

    repeat = run.gener(level, say=quiet)
    if repeat.skipped != "up to date":
        raise SystemExit("a level that was already generated was generated again")

    # -choose asks for a subset, and is satisfied by what is already there.
    subset = run.gener(level, choose=[1], say=quiet)
    if subset.skipped != "up to date":
        raise SystemExit("a -choose subset already present was regenerated")

    # An empty cYY/ is a directory somebody made, not a configuration genersod
    # wrote, so it does not count as done.
    for entry in made[0].iterdir():
        entry.unlink()
    partial = run.gener(level, choose=[1], say=quiet)
    if partial.skipped:
        raise SystemExit("an empty configuration directory was counted as generated")

    required = made[0] / "configuration.cif"
    required.unlink()
    (made[0] / "OUTCAR").touch()
    assert not run.gener(level, choose=[1], say=quiet).skipped
    assert required.is_file()

    # A level with no ENSEMBLE says what to do about it rather than failing deep
    # inside genersod.
    (level / "ENSEMBLE").unlink()
    try:
        run.gener(level, say=quiet)
    except SodLayoutError as exc:
        if "comb" not in str(exc):
            raise SystemExit(f"the missing-ENSEMBLE message does not help: {exc}")
    else:
        raise SystemExit("a level with no ENSEMBLE was generated anyway")


with tempfile.TemporaryDirectory() as raw:
    root = pathlib.Path(raw)
    for name in ("INSOD", "SGO", "template_input.gin", "catlow.lib"):
        shutil.copy2(EXAMPLE.parent / "FILER1_gulp" / name, root)
    run.comb(root, say=quiet)
    level = root / "n04"
    assert run.gener(level, choose=[1], say=quiet).skipped
    template = root / "template_input.gin"
    stamp = next(level.glob("c*/input.gin")).stat().st_mtime + 10
    os.utime(template, (stamp, stamp))
    assert not run.gener(level, choose=[1], say=quiet).skipped

with tempfile.TemporaryDirectory() as raw:
    import math

    level = pathlib.Path(raw)
    shutil.copy(ROOT / "examples/example04/n02/ENSEMBLE", level)
    energies = level / "ENERGIES"
    temperatures = level / "TEMPERATURES"
    for bad in ("3 NaN", "3 Inf", "3 /", "3 0\n3 1", "3 0\n4 9", "3 0 extra"):
        energies.write_text("1 0\n2 1\n" + bad + "\n")
        result = run.stat(level, check=False, say=quiet)
        assert not result.ok and "at line" in result.output, (bad, result.output)
    energies.write_text("# test\n3 0 # inline\n2 1\n1\t0d0\n")
    for bad in ("invalid", "-1", "NaN", "300 600", "/"):
        temperatures.write_text("300\n" + bad + "\n600\n")
        result = run.stat(level, check=False, say=quiet)
        assert not result.ok and "line 2" in result.output, (bad, result.output)
    temperatures.write_text("".join(f"{i}\n" for i in range(1001)))
    (level / "DATA").write_text("11\n" + "".join((str(i) + " ") * 11 + "\n" for i in (1, 2, 3)))
    (level / "SPECTRA").write_text("1\n1\n2\n3\n")
    (level / "XSPEC").write_text("0\n")
    run.stat(level, say=quiet)
    rows = (level / "ave_data.dat").read_text().splitlines()
    assert len(rows) == 1003 and all(len(r.split()) == 12 for r in rows[1:])
    assert list(map(float, rows[1].split()[1:])) == [1.5] * 11
    assert float((level / "ave_spectra.dat").read_text().splitlines()[1].split()[1]) == 1.5
    entropy = float((level / "thermodynamics.dat").read_text().splitlines()[1].split()[-1])
    assert math.isclose(entropy, 8.617333262e-5 * math.log(16), rel_tol=3e-6)

print("ok")
