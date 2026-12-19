"""Build a small two-level SODPROJECT with sparse labels, for the end-to-end test.

n04 uses two-digit cYY and n02 one digit, so discovery has to parse the padding
rather than assume it.  Only the first 8 of n04 are labelled, and n02 is left
entirely unlabelled: predictions must still cover it.
"""
import pathlib
import shutil
import sys

import numpy as np
from ase.io import read

source = pathlib.Path(sys.argv[1])
target = pathlib.Path(sys.argv[2])
for name in ("INSOD", "SGO"):
    shutil.copy2(source / name, target / name)

available = sorted(
    d for d in (source / "n04").glob("c*") if (d / "configuration.cif").is_file()
)
if len(available) < 12:
    raise SystemExit("not enough committed configurations to build the test project")

for position, directory in enumerate(available[:12], start=1):
    made = target / "n04" / f"c{position:02d}"
    made.mkdir(parents=True)
    shutil.copy2(directory / "configuration.cif", made / "configuration.cif")
for position, directory in enumerate(available[:3], start=1):
    made = target / "n02" / f"c{position}"
    made.mkdir(parents=True)
    shutil.copy2(directory / "configuration.cif", made / "configuration.cif")

for directory in sorted((target / "n04").glob("c*"))[:8]:
    atoms = read(str(directory / "configuration.cif"))
    symbols = atoms.get_chemical_symbols()
    nickel = [i for i, s in enumerate(symbols) if s == "Ni"]
    rows = ["# synthetic labels for the regression test -- not DFT",
            "# atom_index property_value"]
    for index in nickel:
        near = atoms.get_distances(index, [j for j in nickel if j != index], mic=True)
        value = -640.0 + 5.0 * float(np.sum(np.exp(-((near - 3.0) ** 2))))
        rows.append(f"{index + 1}  {value:.4f}")
    (directory / "ATOMDATA").write_text("\n".join(rows) + "\n")

print("ok")
