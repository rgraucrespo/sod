"""The atom order a label indexes must be the order in the file.

genersod writes one atom order and every FILER format expresses it, so a label
written against configuration.cif names the same atom in POSCAR.  A reader that
expands symmetry or merges a shared site would break that quietly, which is why
structures are validated against the raw file rather than trusted.
"""
import pathlib
import sys
import tempfile

sys.path.insert(0, sys.argv[1])
import pysod.structures as D  # noqa: E402

root = pathlib.Path(sys.argv[1])
cif = root / "examples/example01/FILER0_mace/n04/c01/configuration.cif"
poscar = root / "examples/example01/FILER11_vasp/n04/c01/POSCAR"
if cif.is_file() and poscar.is_file():
    a = D.read_structure(cif, "cif", context="n04/c01")
    b = D.read_structure(poscar, "vasp", context="n04/c01")
    assert a.symbols == b.symbols, "CIF and POSCAR atom orders differ"
    assert a.symbols[0] == "Ni" and a.symbols[-1] == "O", a.symbols[:2]
    assert len(a.digest) == 64 and a.digest != b.digest

# Format is never guessed from an extensionless name that is not POSCAR or
# CONTCAR: reading a CONTCAR as CIF is the silent misread this guards against.
for name, want in [("configuration.cif", "cif"), ("POSCAR", "vasp"),
                   ("CONTCAR", "vasp"), ("relaxed.cif", "cif"),
                   ("relaxed_POSCAR", "vasp")]:
    assert D.structure_format(name) == want, name
try:
    D.structure_format("mystery")
except D.TrainLocalError:
    pass
else:
    raise SystemExit("guessed the format of an unrecognised filename")

tmp = pathlib.Path(tempfile.mkdtemp())
CELL = """_cell_length_a 4.2
_cell_length_b 4.2
_cell_length_c 4.2
_cell_angle_alpha 90.0
_cell_angle_beta 90.0
_cell_angle_gamma 90.0
"""
(tmp / "expanded.cif").write_text(
    "data_x\n" + CELL + "_symmetry_space_group_name_H-M 'F m -3 m'\n"
    "_symmetry_Int_Tables_number 225\n"
    "loop_\n_atom_site_label\n_atom_site_type_symbol\n"
    "_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
    "Mg1 Mg 0.0 0.0 0.0\nO1  O  0.5 0.5 0.5\n"
)
(tmp / "partial.cif").write_text(
    "data_x\n" + CELL + "_symmetry_space_group_name_H-M 'P 1'\n"
    "loop_\n_atom_site_label\n_atom_site_type_symbol\n"
    "_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
    "_atom_site_occupancy\n"
    "Mg1 Mg 0.0 0.0 0.0 0.5\nNi1 Ni 0.0 0.0 0.0 0.5\nO1  O  0.5 0.5 0.5 1.0\n"
)
(tmp / "POSCAR").write_text(
    "vasp4\n1.0\n4.2 0 0\n0 4.2 0\n0 0 4.2\n  1  1\nDirect\n0 0 0\n0.5 0.5 0.5\n"
)

for name, fmt, what in [
    ("expanded.cif", "cif", "a symmetry-expanded CIF"),
    ("partial.cif", "cif", "a partially occupied CIF"),
    ("POSCAR", "vasp", "a VASP 4 POSCAR with no species line"),
]:
    try:
        D.read_structure(tmp / name, fmt, context="n01/c01")
    except D.TrainLocalError:
        pass
    else:
        raise SystemExit(f"accepted {what}; labels would be remapped silently")

print("ok")
