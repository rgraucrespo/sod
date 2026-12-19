"""ATOMDATA -> PEAKS: the same numbers, and never a row out of place.

A PEAKS row is positional -- ``peaks2spec`` broadens row *m* and ``statsod``
weights it by configuration *m*'s degeneracy -- so the failure this tool has to
prevent is not a crash but a silent shift: one absent configuration moves every
later row onto the wrong degeneracy and still produces a plausible spectrum.

The first check is the one that matters most, because it uses real committed
data rather than a fixture: example21's ATOMDATA and example05's PEAKS are two
renderings of the same DFT calculation, so converting one must reproduce the
other.
"""
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(sys.argv[1])
TOOL = str(ROOT / "bin" / "sod_atomdata2peaks.sh")


def run(cwd, *args):
    return subprocess.run([TOOL, *args], cwd=cwd, capture_output=True, text=True)


def project(tmp: Path) -> Path:
    """A minimal SODPROJECT: what find_project_root and config_dirs need."""
    (tmp / "INSOD").write_text("# minimal\n")
    (tmp / "SGO").write_text("1\n")
    return tmp


def level(root: Path, name: str, rows: list[list[tuple[int, float]]]) -> Path:
    directory = root / name
    directory.mkdir()
    (directory / "ENSEMBLE").write_text(
        f"Enumerated ensemble: {len(rows)} configurations; sum_degeneracies = {len(rows)}\n"
    )
    for index, values in enumerate(rows, start=1):
        config = directory / f"c{index:02d}"
        config.mkdir()
        (config / "ATOMDATA_PRED").write_text(
            "# property: test\n"
            + "".join(f"{i}  {v:.6f}\n" for i, v in values)
        )
    return directory


# ── the round trip against real data ─────────────────────────────────────────

reference = ROOT / "examples" / "example05"
source = ROOT / "examples" / "example21"
levels = sorted(p.name for p in reference.glob("n*") if (p / "PEAKS").is_file())
assert levels, "example05 ships no PEAKS to check against"

with tempfile.TemporaryDirectory() as raw:
    work = Path(raw) / "example21"
    # Copy only what the tool reads: INSOD/SGO and the ATOMDATA files.
    work.mkdir()
    (work / "INSOD").write_text((source / "INSOD").read_text())
    (work / "SGO").write_text((source / "SGO").read_text())
    for name in levels:
        (work / name).mkdir()
        (work / name / "ENSEMBLE").write_text((source / name / "ENSEMBLE").read_text())
        for config in sorted((source / name).glob("c*")):
            if not config.is_dir():
                continue
            (work / name / config.name).mkdir()
            (work / name / config.name / "ATOMDATA").write_text(
                (config / "ATOMDATA").read_text()
            )

    worst = 0.0
    compared = 0
    for name in levels:
        done = run(work, "-file", "ATOMDATA", "-level", name, "-q")
        assert done.returncode == 0, f"{name}: {done.stderr}"
        want = [l for l in (reference / name / "PEAKS").read_text().splitlines() if l.strip()]
        got = [l for l in (work / name / "PEAKS").read_text().splitlines() if l.strip()]
        assert len(want) == len(got), f"{name}: {len(want)} rows expected, {len(got)} written"
        for a, b in zip(want, got):
            fa = [float(x) for x in a.split()]
            fb = [float(x) for x in b.split()]
            assert len(fa) == len(fb), f"{name}: {len(fa)} peaks expected, {len(fb)} written"
            for x, y in zip(fa, fb):
                worst = max(worst, abs(x - y))
                compared += 1
    # ATOMDATA carries six decimals, so the two renderings agree to that and no
    # further; anything larger would mean a value reached the wrong column.
    assert compared > 300, compared
    assert worst < 1e-6, worst

# ── the failures worth having a tool for ─────────────────────────────────────

with tempfile.TemporaryDirectory() as raw:
    root = project(Path(raw))
    good = level(root, "n02", [[(3, 1.0), (1, 2.0)], [(2, 3.0), (4, 4.0)]])

    done = run(root, "-q")
    assert done.returncode == 0, done.stderr
    # Sorted by atom index within a row, one row per configuration in cYY order.
    assert (good / "PEAKS").read_text() == "2.0 1.0\n3.0 4.0\n", repr(
        (good / "PEAKS").read_text()
    )

    # Converting twice is harmless: the conversion is deterministic, so a PEAKS
    # identical to what this run would write has already been done. It is left
    # untouched -- mtime included -- rather than rewritten or refused, because a
    # pipeline that is re-run must not fail for having succeeded before.
    stamp = (good / "PEAKS").stat().st_mtime_ns
    again = run(root, "-q")
    assert again.returncode == 0, again.stderr
    assert (good / "PEAKS").stat().st_mtime_ns == stamp, "rewrote an identical PEAKS"
    quiet = run(root)
    assert "already what this run would write" in quiet.stdout, quiet.stdout

    # An existing PEAKS that differs is a real collision, and is never
    # overwritten silently: this is the case where someone would lose a file.
    (good / "PEAKS").write_text("0.0 0.0\n0.0 0.0\n")
    clash = run(root, "-q")
    assert clash.returncode != 0, "overwrote a different PEAKS without -force"
    assert "-force" in clash.stderr, clash.stderr
    assert (good / "PEAKS").read_text() == "0.0 0.0\n0.0 0.0\n", "clobbered it anyway"
    assert run(root, "-q", "-force").returncode == 0
    assert (good / "PEAKS").read_text() == "2.0 1.0\n3.0 4.0\n", "-force did not rewrite"

    # Writing the output over the input is refused before anything is read.
    same = run(root, "-file", "PEAKS", "-out", "PEAKS")
    assert same.returncode != 0, "allowed -out to overwrite -file"

    # A gap: one configuration has no input file. This is the shift that would
    # otherwise pair every later row with the wrong degeneracy.
    (good / "c02" / "ATOMDATA_PRED").unlink()
    (good / "PEAKS").unlink()
    gap = run(root, "-q")
    assert gap.returncode != 0, "wrote a PEAKS with a missing configuration"
    assert "c02" in gap.stderr, gap.stderr
    assert not (good / "PEAKS").exists(), "left a misaligned PEAKS behind"

with tempfile.TemporaryDirectory() as raw:
    root = project(Path(raw))
    # Ragged: unequal value counts cannot make a rectangular table.
    ragged = level(root, "n02", [[(1, 1.0), (2, 2.0)], [(1, 3.0)]])
    done = run(root, "-q")
    assert done.returncode != 0, "wrote a ragged PEAKS"
    assert "c02" in done.stderr and "1" in done.stderr, done.stderr
    assert not (ragged / "PEAKS").exists()

with tempfile.TemporaryDirectory() as raw:
    root = project(Path(raw))
    # A composition with no target atom has no spectrum: an explicit skip, not
    # an empty file that peaks2spec would read as one blank configuration.
    good = level(root, "n02", [[(1, 1.0)], [(1, 2.0)]])
    empty = level(root, "n16", [[], []])
    done = run(root)
    assert done.returncode == 0, done.stderr
    assert (good / "PEAKS").exists()
    assert not (empty / "PEAKS").exists()
    assert "no target atom" in done.stdout, done.stdout

with tempfile.TemporaryDirectory() as raw:
    root = project(Path(raw))
    # Nothing to convert anywhere is a failure with a reason, not a silent 0.
    only_empty = level(root, "n16", [[], []])
    done = run(root)
    assert done.returncode != 0, "reported success having written nothing"
    assert not (only_empty / "PEAKS").exists()
    assert "holds a value" in done.stderr, done.stderr

with tempfile.TemporaryDirectory() as raw:
    root = project(Path(raw))
    # Every level is validated before any is written, so a collision on the
    # last level must not leave the earlier ones converted and the rest not.
    first = level(root, "n02", [[(1, 1.0)], [(1, 2.0)]])
    second = level(root, "n03", [[(1, 3.0)], [(1, 4.0)]])
    (second / "PEAKS").write_text("stale\n")
    done = run(root, "-q")
    assert done.returncode != 0, "wrote past a collision"
    assert not (first / "PEAKS").exists(), "converted n02 before failing on n03"
    assert (second / "PEAKS").read_text() == "stale\n", "clobbered the collision"

# ── an ENSEMBLE that disagrees with the directories ──────────────────────────

with tempfile.TemporaryDirectory() as raw:
    root = project(Path(raw))
    short = level(root, "n02", [[(1, 1.0)], [(1, 2.0)]])
    (short / "ENSEMBLE").write_text(
        "Enumerated ensemble: 3 configurations; sum_degeneracies = 3\n"
    )
    done = run(root, "-q")
    assert done.returncode != 0, "ignored a level missing a configuration directory"
    assert not (short / "PEAKS").exists()

# ── the preference list: calculated where it exists, predicted elsewhere ─────
#
# Once some configurations have been run with DFT, both files are present in
# them, and the calculated value is the one to use: the surrogate was fitted to
# it, so taking the prediction instead substitutes a fitted number for the
# number it was fitted to. The two fixtures below carry deliberately different
# values for the same atoms, so picking the wrong file cannot pass.

def measured(directory: Path, values: list[tuple[int, float]]) -> None:
    """Add an ATOMDATA beside the ATOMDATA_PRED that level() wrote."""
    (directory / "ATOMDATA").write_text(
        "# property: test\n" + "".join(f"{i}  {v:.6f}\n" for i, v in values)
    )


with tempfile.TemporaryDirectory() as raw:
    root = project(Path(raw))
    mixed = level(root, "n02", [[(1, 1.0), (2, 2.0)],
                                [(1, 3.0), (2, 4.0)],
                                [(1, 5.0), (2, 6.0)]])
    # Only the middle configuration was calculated, and its values differ.
    measured(mixed / "c02", [(1, 30.0), (2, 40.0)])

    # The default is unchanged: predictions everywhere, the calculated file
    # ignored unless it is asked for.
    assert run(root, "-q").returncode == 0
    assert (mixed / "PEAKS").read_text() == "1.0 2.0\n3.0 4.0\n5.0 6.0\n", (
        "default stopped being ATOMDATA_PRED alone"
    )
    (mixed / "PEAKS").unlink()

    # The preference list takes ATOMDATA for c02 and the prediction for the rest.
    done = run(root, "-file", "ATOMDATA,ATOMDATA_PRED")
    assert done.returncode == 0, done.stderr
    assert (mixed / "PEAKS").read_text() == "1.0 2.0\n30.0 40.0\n5.0 6.0\n", repr(
        (mixed / "PEAKS").read_text()
    )
    # and says which file each configuration came from, because a silent mix is
    # exactly the kind of thing that is discovered months later.
    assert "1 from ATOMDATA" in done.stdout, done.stdout
    assert "2 from ATOMDATA_PRED" in done.stdout, done.stdout
    (mixed / "PEAKS").unlink()

    # Order is a preference, not a set: reversing it prefers the prediction.
    assert run(root, "-q", "-file", "ATOMDATA_PRED,ATOMDATA").returncode == 0
    assert (mixed / "PEAKS").read_text() == "1.0 2.0\n3.0 4.0\n5.0 6.0\n", (
        "preference order ignored"
    )
    (mixed / "PEAKS").unlink()

    # A name repeated in the list is a mistake rather than a no-op.
    repeated = run(root, "-file", "ATOMDATA,ATOMDATA")
    assert repeated.returncode != 0, "accepted a repeated -file name"
    assert "repeats" in repeated.stderr, repeated.stderr

    # The output may not be one of the inputs, however many are listed.
    clash = run(root, "-file", "ATOMDATA,PEAKS")
    assert clash.returncode != 0, "allowed -out to be one of the -file names"


with tempfile.TemporaryDirectory() as raw:
    # A sparse ATOMDATA cannot be mixed with a dense prediction: PEAKS is
    # rectangular, so this has to be refused rather than padded.
    root = project(Path(raw))
    ragged = level(root, "n02", [[(1, 1.0), (2, 2.0)], [(1, 3.0), (2, 4.0)]])
    measured(ragged / "c01", [(1, 30.0)])          # one atom labelled, not two
    done = run(root, "-file", "ATOMDATA,ATOMDATA_PRED")
    assert done.returncode != 0, "wrote a ragged PEAKS from a sparse ATOMDATA"
    assert "more than one file" in done.stderr, done.stderr
    assert not (ragged / "PEAKS").exists()


with tempfile.TemporaryDirectory() as raw:
    # None of the listed names present anywhere is still an error, and names
    # all of them.
    root = project(Path(raw))
    level(root, "n02", [[(1, 1.0)], [(1, 2.0)]])
    done = run(root, "-file", "ATOMDATA,ATOMDATA_OTHER")
    assert done.returncode != 0, "converted a level with none of the inputs"
    assert "ATOMDATA or ATOMDATA_OTHER" in done.stderr, done.stderr


print("ok")
