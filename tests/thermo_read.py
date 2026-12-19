"""Reading what statsod wrote: the awkward rows, and every real file in the tree.

``statsod`` writes this table for people, so it has an ``Infinite`` row and a
bare ``-`` where a free energy would be meaningless. Those are exactly the two
things a quick parser in a notebook cell gets wrong, which is why the parser
lives in ``pysod.thermo`` instead.

``ave_data.dat`` is checked the same way.  It has the same ``Infinite`` row and
a column count that only ``DATA`` knows, so the number of columns is taken from
the file rather than assumed -- and a row that disagrees with the rest is an
error, because a short row would shift the columns of a table whose meaning
lives outside it.

The last check is the one with teeth: every ``thermodynamics.dat`` committed in
the repository has to parse, so a change to the Fortran output format breaks a
test here rather than a plot somewhere.
"""
import math
import pathlib
import sys

sys.path.insert(0, sys.argv[1])
from pysod import thermo  # noqa: E402

ROOT = pathlib.Path(sys.argv[1])

TABLE = """       T/K            E/eV            F/eV         S/(eV/K)
       0.0       -310.9732       -310.9732  0.000000E+00
     300.0       -310.9732       -311.0195  0.154475E-03
    2000.0       -310.7867       -311.4358  0.324528E-03
  Infinite       -310.6119         -        0.366107E-03
"""

table = thermo.parse_thermodynamics(TABLE)

if [row.temperature for row in table.finite] != [0.0, 300.0, 2000.0]:
    raise SystemExit(f"wrong finite temperatures: {table.temperatures}")
if len(table.rows) != 4:
    raise SystemExit(f"expected 4 rows, got {len(table.rows)}")

# The infinite row is a row, not a special case the caller has to strip.
limit = table.infinite
if limit is None or not math.isinf(limit.temperature):
    raise SystemExit("the Infinite row was not recognised")
if limit.free_energy is not None:
    raise SystemExit("the '-' free energy was read as a number")
if limit.energy != -310.6119 or limit.entropy != 0.366107e-03:
    raise SystemExit(f"the infinite row was misread: {limit}")

if table.energy_at(300.0) != -310.9732:
    raise SystemExit("energy_at returned the wrong row")
if table.at(float("inf")) is not limit:
    raise SystemExit("the infinite row is not reachable by temperature")

# A temperature that was never calculated is refused rather than approximated:
# answering about 900 K with the 2000 K row would be a plausible wrong number.
try:
    table.energy_at(900.0)
except KeyError as exc:
    if "TEMPERATURES" not in str(exc):
        raise SystemExit(f"the refusal does not say how to fix it: {exc}")
else:
    raise SystemExit("a temperature that was never calculated was answered")

# A truncated or corrupt row is an error naming the line, not a silent gap: a
# thermodynamics table missing a temperature becomes a hole in a plot.
for broken, why in (
    ("       T/K            E/eV\n     300.0       -310.9\n", "short row"),
    ("       T/K   E/eV   F/eV   S\n   300.0   x   y   z\n", "non-numeric row"),
    ("       T/K            E/eV            F/eV         S/(eV/K)\n", "no rows"),
):
    try:
        thermo.parse_thermodynamics(broken)
    except ValueError:
        pass
    else:
        raise SystemExit(f"a {why} was accepted")

# Every real file in the tree, whoever wrote it: statsod, gcstatsod, or a CPME
# regression reference.
files = sorted(ROOT.glob("examples/**/thermodynamics.dat"))
if not files:
    raise SystemExit("no committed thermodynamics.dat found to check against")
for path in files:
    real = thermo.read_thermodynamics(path)
    if not real.finite and real.infinite is None:
        raise SystemExit(f"{path}: parsed to nothing")
    for row in real.rows:
        if row.energy != row.energy:                    # NaN
            continue
        if row.free_energy is not None and row.free_energy > row.energy + 1e-6:
            raise SystemExit(
                f"{path}: F > E at T = {row.temperature}, which cannot happen "
                "with a non-negative entropy -- columns may have moved"
            )

# read_thermodynamics takes the directory too, since that is what a caller has.
level = ROOT / "examples" / "example04" / "n04"
if level.is_dir():
    if thermo.read_thermodynamics(level).rows != thermo.read_thermodynamics(
            level / "thermodynamics.dat").rows:
        raise SystemExit("reading a directory and a file disagreed")

# ── ave_data.dat: the same table for an observable rather than the energy ────

AVERAGES = """        T    Average data
       0.0      7.7480    465.1150
     900.0      7.7487    465.2419
  Infinite      7.7534    466.1033
"""

data = thermo.parse_ave_data(AVERAGES)
if data.columns != 2:
    raise SystemExit(f"expected 2 averaged columns, got {data.columns}")
if [row.temperature for row in data.finite] != [0.0, 900.0]:
    raise SystemExit(f"wrong finite temperatures: {data.temperatures}")
if data.infinite is None or not math.isinf(data.infinite.temperature):
    raise SystemExit("the Infinite row of ave_data.dat was not recognised")
if data.column_at(900.0) != 7.7487 or data.column_at(math.inf, 1) != 466.1033:
    raise SystemExit("the wrong column or row came back")
try:
    data.column_at(900.0, 2)
except IndexError:
    pass
else:
    raise SystemExit("a column that is not there was returned")
try:
    data.at(300.0)
except KeyError:
    pass
else:
    raise SystemExit("a temperature statsod was not given was answered anyway")

# One column is as valid as four -- DATA holds whatever the user put in it --
# but a row that disagrees with the others is an error rather than a shift.
if thermo.parse_ave_data("        T    Average data\n     0.0   3.9\n").columns != 1:
    raise SystemExit("a single-column ave_data.dat was not read")
for broken, why in (
    ("        T    Average data\n   0.0   3.9   4.1\n   900.0   3.9\n", "ragged table"),
    ("        T    Average data\n   0.0\n", "row with no averages"),
    ("        T    Average data\n   0.0   x\n", "non-numeric row"),
    ("        T    Average data\n", "no rows"),
):
    try:
        thermo.parse_ave_data(broken)
    except ValueError:
        pass
    else:
        raise SystemExit(f"a {why} was accepted")

# And every committed one, which is where a change to the Fortran format shows.
for path in sorted(ROOT.glob("examples/**/ave_data.dat")):
    real = thermo.read_ave_data(path)
    if real.columns == 0:
        raise SystemExit(f"{path}: parsed to nothing")
    if real.infinite is None:
        raise SystemExit(f"{path}: no infinite-temperature row")

print("ok")
