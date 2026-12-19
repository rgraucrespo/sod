"""CELL to DATA, and the misalignment that conversion exists to prevent.

The cell extractors write ``nXX/CELL``; ``statsod`` averages observables from
``nXX/DATA``, which is the same table with its column count on the first line.
The conversion is trivial, and the reason it is a tool rather than a shell
one-liner is that both files are *positional*: row *m* is configuration *m*,
weighted by that configuration's degeneracy. A CELL one row short does not
produce an average with a configuration missing, it produces every later
configuration weighted by the wrong degeneracy and an answer that looks fine.
So what is checked here is mostly the refusals.

The end of the file runs the real chain on a copy of example04 -- CELL to DATA
to ``statsod`` -- and checks the averaged lattice parameter against a weighted
mean computed here from ENSEMBLE and the probabilities, which is the arithmetic
the notebook's plot depends on.
"""
import math
import pathlib
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, sys.argv[1])
from pysod import cell, cell2data, ensemble, thermo   # noqa: E402
from pysod.paths import SodLayoutError                # noqa: E402

ROOT = pathlib.Path(sys.argv[1]).resolve()
EXAMPLE = ROOT / "examples" / "example04"

# ── the reader ───────────────────────────────────────────────────────────────

rows = cell.read_cell_file(EXAMPLE / "n04" / "CELL", "cub")
if len(rows) != 6 or any(len(row) != 2 for row in rows):
    raise SystemExit(f"n04/CELL is 6 rows of 2 columns, read {len(rows)} rows")

# The lattice system is not recorded in the file, so it can only be checked
# against the column count -- and that check has to actually fire.
for wrong in ("ort", "tri"):
    try:
        cell.read_cell_file(EXAMPLE / "n04" / "CELL", wrong)
    except cell.CellFileError:
        pass
    else:
        raise SystemExit(f"a 2-column CELL was accepted as {wrong}")

with tempfile.TemporaryDirectory() as directory:
    ragged = pathlib.Path(directory) / "CELL"
    ragged.write_text("7.7 466.9\n7.8\n")
    try:
        cell.read_cell_file(ragged)
    except cell.CellFileError:
        pass
    else:
        raise SystemExit("a ragged CELL was read as a table")

# ── the conversion, and what it refuses ──────────────────────────────────────


def copy_example():
    directory = pathlib.Path(tempfile.mkdtemp())
    project = directory / "example04"
    shutil.copytree(EXAMPLE, project)
    for data in project.glob("n0*/DATA"):
        data.unlink()
    return project


project = copy_example()
conversion = cell2data.convert(project, lattice="cub", say=lambda *_: None)
if len(conversion.written) != 9:
    raise SystemExit(f"expected 9 DATA files, wrote {len(conversion.written)}")

for level in sorted(project.glob("n0*")):
    lines = (level / "DATA").read_text().splitlines()
    cells = (level / "CELL").read_text().splitlines()
    if lines[0].split() != ["2"]:
        raise SystemExit(f"{level.name}/DATA does not start with its column count")
    if lines[1:] != cells:
        raise SystemExit(f"{level.name}/DATA does not hold the CELL rows verbatim")

# Converting twice is not an error and not a rewrite: the file already there is
# exactly what this run would write, which is a stronger statement than a
# recorded signature could make.
again = cell2data.convert(project, lattice="cub", say=lambda *_: None)
if again.written or len(again.reused) != 9:
    raise SystemExit(f"a second conversion wrote {len(again.written)} file(s)")

# DATA can hold any observable, so one that is *not* what this run would write
# is a collision rather than a stale copy of its own work.
(project / "n04" / "DATA").write_text("1\n1.0\n2.0\n3.0\n4.0\n5.0\n6.0\n")
try:
    cell2data.convert(project, lattice="cub", say=lambda *_: None)
except SodLayoutError as exc:
    if "n04" not in str(exc):
        raise SystemExit(f"the collision message does not name the level: {exc}")
else:
    raise SystemExit("an unrelated DATA file was overwritten without -force")
cell2data.convert(project, lattice="cub", force=True, say=lambda *_: None)

# A CELL that does not cover its ENSEMBLE is the dangerous case, and the whole
# reason for the tool: it must be refused, and no level may be written before
# the refusal, or a project ends up half converted.
short = copy_example()
lines = (short / "n04" / "CELL").read_text().splitlines()
(short / "n04" / "CELL").write_text("\n".join(lines[:-1]) + "\n")
try:
    cell2data.convert(short, lattice="cub", say=lambda *_: None)
except SodLayoutError as exc:
    if "positional" not in str(exc):
        raise SystemExit(f"the coverage message does not say why: {exc}")
else:
    raise SystemExit("a CELL short of its ENSEMBLE was converted")
written = sorted(p.parent.name for p in short.glob("n0*/DATA"))
if written:
    raise SystemExit(f"levels written before the refusal: {written}")

# A level with no CELL is skipped, not an error: not every project extracts
# cells everywhere.
(short / "n04" / "CELL").unlink()
partial = cell2data.convert(short, lattice="cub", say=lambda *_: None)
if len(partial.written) != 8:
    raise SystemExit(f"expected 8 levels converted, got {len(partial.written)}")
if (short / "n04" / "DATA").exists():
    raise SystemExit("a level with no CELL was given a DATA file")
shutil.rmtree(short.parent)

# ── the whole chain, against a weighted mean computed here ───────────────────

stat = ROOT / "bin" / "sod_stat.sh"
if not (ROOT / "bin" / "statsod").is_file():
    print("ok")                                  # nothing built to run
    raise SystemExit(0)

level = project / "n04"
subprocess.run([str(stat)], cwd=level, check=True,
               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

averaged = thermo.read_ave_data(level)
degeneracies = [config.degeneracy
                for config in ensemble.read(level / "ENSEMBLE").configurations]
parameters = [row[0] for row in cell.read_cell_file(level / "CELL", "cub")]
if len(degeneracies) != len(parameters):
    raise SystemExit("ENSEMBLE and CELL disagree on the number of configurations")

# The infinite-temperature limit is the one this test can compute without
# redoing the statistical mechanics: the energies drop out and each
# configuration is left carrying its degeneracy.
limit = sum(w * a for w, a in zip(degeneracies, parameters)) / sum(degeneracies)
reported = averaged.column_at(math.inf)
if abs(reported - limit) > 5e-4:
    raise SystemExit(
        f"ave_data.dat reports <a> = {reported} at T -> infinity; the "
        f"degeneracy-weighted mean of CELL is {limit}"
    )

# And every finite temperature lies between the smallest and largest row, which
# no weighted mean of them can leave.
for temperature in averaged.temperatures:
    value = averaged.column_at(temperature)
    if not min(parameters) - 5e-4 <= value <= max(parameters) + 5e-4:
        raise SystemExit(
            f"<a> = {value} at {temperature} K is outside the range of CELL "
            f"({min(parameters)} to {max(parameters)})"
        )

# The rows are positional, so a shifted CELL has to change the answer -- if it
# did not, the degeneracies would not be reaching the values at all.
shifted = parameters[1:] + parameters[:1]
shifted_limit = sum(w * a for w, a in zip(degeneracies, shifted)) / sum(degeneracies)
if abs(shifted_limit - limit) < 1e-5:
    raise SystemExit("this level cannot detect a misalignment; pick another")

shutil.rmtree(project.parent)
print("ok")
