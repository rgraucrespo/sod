"""VASP NMR shieldings into ATOMDATA, and the atom order that has to survive.

The arithmetic here is a subtraction.  What can go wrong is the mapping: VASP
groups atoms by element in the POSCAR because its format demands one count per
element, while SOD's CIF keeps the order ``genersod`` built, so ion N is usually
not atom N.  Getting that wrong attaches every shift to the wrong atom and still
produces a spectrum that looks entirely reasonable, which is why the mapping is
matched on positions and why the nastiest case below -- atoms of one element
permuted among themselves -- is tested explicitly.  It passes any check based on
element identity.

The OUTCAR fixture reproduces the block a real ``LCHIMAG = .TRUE.`` run writes,
copied from VASP 6.6.1 output rather than from the manual.
"""
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(sys.argv[1])
sys.path.insert(0, str(ROOT))
TOOL = str(ROOT / "bin" / "sod_vasp_nmr.sh")

from pysod.calculators import vasp                      # noqa: E402
from pysod.calculators.vasp import VaspError            # noqa: E402


def outcar(shieldings) -> str:
    """An OUTCAR carrying just the CSA block, in VASP 6's exact layout."""
    lines = [
        " running on    8 total cores",
        " ------------------------------------------------------------------",
        "  Absolute Chemical Shielding Tensors",
        "  VALENCE ONLY (Space Group Symmetrized)",
        " ",
        " ORBITAL CONTRIBUTION (DIAMAGNETIC + PARAMAGNETIC)",
        "  ion  BDIR              X              Y              Z",
    ]
    for index, value in enumerate(shieldings, start=1):
        lines += [
            f"    {index}     1    {value:12.6f}       0.000000      -0.000000",
            f"          2       0.000000    {value:12.6f}      -0.000000",
            f"          3       0.000000      -0.000000    {value:12.6f}",
        ]
    lines += [
        " ",
        " ------------------------------------------------------------------",
        "  CSA tensor (J. Mason, Solid State Nucl. Magn. Reson. 2, 285 (1993))",
        "  for chemical shielding  (including the isotropic core contribution)",
        " ",
        "                 EXCLUDING G=0 CONTRIBUTION              INCLUDING G=0 CONTRIBUTION",
        "  ion  BDIR            X           Y           Z                X           Y           Z",
        "          (   iso_shield        span        skew ) (   iso_shield        span        skew )",
        " ------------------------------------------------------------------",
    ]
    for index, value in enumerate(shieldings, start=1):
        with_g0 = value + 10.0
        lines += [
            f"    {index}     1    {value:10.4f}      0.0000     -0.0000       {with_g0:10.4f}      0.0000     -0.0000",
            f"          2       0.0000  {value:10.4f}     -0.0000           0.0000  {with_g0:10.4f}     -0.0000",
            f"          3       0.0000     -0.0000  {value:10.4f}           0.0000     -0.0000  {with_g0:10.4f}",
            f"          (    {value:10.4f}      0.0000      0.0000 ) (    {with_g0:10.4f}      0.0000      0.0000 )",
            " ",
        ]
    lines += [
        " General timing and accounting informations for this job:",
        "                  Total CPU time used (sec):      397.763",
    ]
    return "\n".join(lines) + "\n"


def outcar_legacy(shieldings, with_core=True) -> str:
    """An OUTCAR in the VASP 6.4.3 layout, which prints -sigma.

    Two plain tables rather than per-ion BDIR rows, and the printed isotropic
    value is the negative of the shielding. ``with_core=False`` drops the
    valence-and-core table, which the reader must refuse rather than silently
    fall back to the valence-only numbers.
    """
    lines = [
        " running on    8 total cores",
        " ------------------------------------------------------------------",
        "  CSA tensor (J. Mason, Solid State Nucl. Magn. Reson. 2, 285 (1993))",
        " ---------------------------------------------------------------------",
        "             EXCLUDING G=0 CONTRIBUTION             INCLUDING G=0 CONTRIBUTION",
        "         -----------------------------------   -----------------------------------",
        "  ATOM    ISO_SHIFT        SPAN        SKEW     ISO_SHIFT        SPAN        SKEW",
        " ---------------------------------------------------------------------",
        "  (absolute, valence only)",
    ]
    # The valence-only table carries different numbers; if the reader ever picks
    # it up by mistake the test values below will not match.
    for index, value in enumerate(shieldings, start=1):
        lines.append(f"  {index:4d}  {-value:12.4f}      0.0000      0.0000"
                     f"  {-(value + 999.0):12.4f}      0.0000      0.0000")
    lines.append(" ---------------------------------------------------------------------")
    if with_core:
        lines.append("  (absolute, valence and core)")
        for index, value in enumerate(shieldings, start=1):
            lines.append(f"  {index:4d}  {-value:12.4f}      0.0000      0.0000"
                         f"  {-(value + 10.0):12.4f}      0.0000      0.0000")
        lines.append(" ---------------------------------------------------------------------")
    lines += [
        " General timing and accounting informations for this job:",
        "                  Total CPU time used (sec):      430.828",
    ]
    return "\n".join(lines) + "\n"

# A configuration in SOD's order: the cation sublattice first, with the
# substituted atoms sitting among them, then the anions. VASP will regroup it.
SOD_SYMBOLS = ["Li", "Ti", "Li", "Li", "Ti", "O", "O", "O"]
SOD_POSITIONS = [
    (0.00, 0.00, 0.00), (0.50, 0.00, 0.00), (0.00, 0.50, 0.00),
    (0.00, 0.00, 0.50), (0.50, 0.50, 0.00), (0.25, 0.25, 0.25),
    (0.75, 0.25, 0.25), (0.25, 0.75, 0.25),
]


def write_cif(path: Path, symbols=SOD_SYMBOLS, positions=SOD_POSITIONS) -> Path:
    rows = "\n".join(
        f"{symbol}{index + 1}  {symbol}  {p[0]:.7f}  {p[1]:.7f}  {p[2]:.7f}"
        for index, (symbol, p) in enumerate(zip(symbols, positions))
    )
    path.write_text(
        "data_c1\n"
        "_cell_length_a 8.0\n_cell_length_b 8.0\n_cell_length_c 8.0\n"
        "_cell_angle_alpha 90.0\n_cell_angle_beta 90.0\n_cell_angle_gamma 90.0\n"
        "loop_\n_symmetry_equiv_pos_as_xyz\n'x, y, z'\n"
        "loop_\n_atom_site_label\n_atom_site_type_symbol\n"
        "_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n" + rows + "\n"
    )
    return path


def write_poscar(path: Path, symbols=SOD_SYMBOLS, positions=SOD_POSITIONS) -> list[int]:
    """POSCAR in VASP's grouped order, as sw_write_poscar writes it.

    Returns the structure index of each ion, which is what the reader must
    independently rediscover.
    """
    unique: list[str] = []
    for symbol in symbols:
        if symbol not in unique:
            unique.append(symbol)
    order = [i for species in unique for i, s in enumerate(symbols) if s == species]
    body = "\n".join(
        f"  {positions[i][0]:.8f}  {positions[i][1]:.8f}  {positions[i][2]:.8f}"
        for i in order
    )
    path.write_text(
        "Generated by SOD\n   1.000000\n"
        "     8.000000      0.000000      0.000000\n"
        "     0.000000      8.000000      0.000000\n"
        "     0.000000      0.000000      8.000000\n"
        "  " + "  ".join(unique) + "\n"
        "  " + "  ".join(str(sum(1 for s in symbols if s == u)) for u in unique) + "\n"
        "Direct\n" + body + "\n"
    )
    return order


# ── the CSA block ────────────────────────────────────────────────────────────

with tempfile.TemporaryDirectory() as raw:
    tmp = Path(raw)
    values = [80.0, 81.5, 82.25, 83.0, 84.5, 300.0, 301.0, 302.0]
    path = tmp / "OUTCAR"
    path.write_text(outcar(values))

    found = vasp.read_shieldings(path)
    assert len(found) == len(values), len(found)
    for shielding, expected in zip(found, values):
        assert abs(shielding.isotropic_no_g0 - expected) < 1e-6
        assert abs(shielding.isotropic - (expected + 10.0)) < 1e-6
        assert abs(shielding.value(False) - expected) < 1e-6
        assert abs(shielding.value(True) - (expected + 10.0)) < 1e-6

    # An OUTCAR from a run without LCHIMAG, or one that stopped early.
    (tmp / "bare").write_text("some output\nGeneral timing and accounting\n")
    try:
        vasp.read_shieldings(tmp / "bare")
    except VaspError as exc:
        assert "LCHIMAG" in str(exc), exc
    else:
        raise AssertionError("accepted an OUTCAR with no CSA block")


# ── the pre-6.6 CSA layout ───────────────────────────────────────────────────
#
# VASP 6.4.3 writes two plain tables instead of per-ion summaries, and prints
# the negative of the shielding. Both have to be handled, because that is the
# version on most HPC installations; LNMRLEG = .TRUE. reproduces it under 6.6.

with tempfile.TemporaryDirectory() as raw:
    tmp = Path(raw)
    values = [80.0, 81.5, 82.25, 300.0]
    path = tmp / "OUTCAR"
    path.write_text(outcar_legacy(values))

    found = vasp.read_shieldings(path)
    assert len(found) == len(values), len(found)
    for shielding, expected in zip(found, values):
        # The fixture prints -sigma; the reader must hand back +sigma.
        assert abs(shielding.isotropic_no_g0 - expected) < 1e-6, shielding
        assert abs(shielding.isotropic - (expected + 10.0)) < 1e-6, shielding

    # The valence-only table alone omits the isotropic core term. Reading it as
    # though it included the core would be wrong by exactly that term, so the
    # reader must refuse rather than quietly use it.
    (tmp / "nocore").write_text(outcar_legacy(values, with_core=False))
    try:
        vasp.read_shieldings(tmp / "nocore")
    except VaspError as exc:
        assert "valence only" in str(exc), exc
        assert "ICHIBARE" in str(exc), exc
    else:
        raise AssertionError("accepted a CSA block with no valence-and-core table")

# ── ion order against structure order ────────────────────────────────────────

with tempfile.TemporaryDirectory() as raw:
    tmp = Path(raw)
    expected_order = write_poscar(tmp / "POSCAR")
    write_cif(tmp / "configuration.cif")

    # The permutation is real: VASP order is not structure order here.
    assert expected_order != list(range(len(SOD_SYMBOLS))), (
        "the fixture must actually exercise a reordering"
    )
    recovered = vasp.ion_to_atom(
        vasp.read_poscar(tmp / "POSCAR"), vasp.read_sod_cif(tmp / "configuration.cif")
    )
    assert recovered == expected_order, (recovered, expected_order)

    # The dangerous case: Li atoms permuted among themselves. An element check
    # passes; a position check does not.
    shuffled = list(SOD_POSITIONS)
    shuffled[0], shuffled[2] = shuffled[2], shuffled[0]
    write_cif(tmp / "shuffled.cif", SOD_SYMBOLS, shuffled)
    mixed = vasp.ion_to_atom(
        vasp.read_poscar(tmp / "POSCAR"), vasp.read_sod_cif(tmp / "shuffled.cif")
    )
    assert mixed != expected_order, (
        "a permutation within one element went unnoticed"
    )

    # A structure that is not the same configuration at all.
    moved = [(p[0] + 0.137, p[1], p[2]) for p in SOD_POSITIONS]
    write_cif(tmp / "other.cif", SOD_SYMBOLS, moved)
    try:
        vasp.ion_to_atom(
            vasp.read_poscar(tmp / "POSCAR"), vasp.read_sod_cif(tmp / "other.cif")
        )
    except VaspError as exc:
        assert "matches no atom" in str(exc), exc
    else:
        raise AssertionError("mapped ions onto a different configuration")

    # Different atom counts are refused before anything else is attempted.
    write_cif(tmp / "short.cif", SOD_SYMBOLS[:6], SOD_POSITIONS[:6])
    try:
        vasp.ion_to_atom(
            vasp.read_poscar(tmp / "POSCAR"), vasp.read_sod_cif(tmp / "short.cif")
        )
    except VaspError as exc:
        assert "not the same configuration" in str(exc), exc
    else:
        raise AssertionError("mapped between cells of different sizes")


# ── shifts, and only for the element asked for ───────────────────────────────

with tempfile.TemporaryDirectory() as raw:
    tmp = Path(raw)
    order = write_poscar(tmp / "POSCAR")
    write_cif(tmp / "configuration.cif")
    # One shielding per ion, in VASP order.
    per_ion = [100.0 + 1.0 * i for i in range(len(SOD_SYMBOLS))]
    (tmp / "OUTCAR").write_text(outcar(per_ion))

    produced = vasp.shifts(
        tmp / "OUTCAR", tmp / "POSCAR", tmp / "configuration.cif",
        element="Li", reference=250.0, include_g0=False,
    )
    # Three Li atoms, at their structure indices, not their ion indices.
    li_structure_indices = [i for i, s in enumerate(SOD_SYMBOLS) if s == "Li"]
    assert sorted(produced) == [i + 1 for i in li_structure_indices], sorted(produced)
    for ion, structure_index in enumerate(order):
        if SOD_SYMBOLS[structure_index] != "Li":
            continue
        assert abs(produced[structure_index + 1] - (250.0 - per_ion[ion])) < 1e-6, ion

    # Including G=0 shifts every value by the same 10 ppm the fixture adds.
    with_g0 = vasp.shifts(
        tmp / "OUTCAR", tmp / "POSCAR", tmp / "configuration.cif",
        element="Li", reference=250.0, include_g0=True,
    )
    for index in produced:
        assert abs((produced[index] - with_g0[index]) - 10.0) < 1e-6

    try:
        vasp.shifts(tmp / "OUTCAR", tmp / "POSCAR", tmp / "configuration.cif",
                    element="Na", reference=250.0)
    except VaspError as exc:
        assert "holds no Na" in str(exc), exc
    else:
        raise AssertionError("wrote labels for an element that is not there")


# ── the wrapper, over a project ──────────────────────────────────────────────

with tempfile.TemporaryDirectory() as raw:
    tmp = Path(raw)
    (tmp / "INSOD").write_text("# minimal\n")
    (tmp / "SGO").write_text("1\n")
    level = tmp / "n02"
    level.mkdir()
    (level / "ENSEMBLE").write_text(
        "Enumerated ensemble: 3 configurations; sum_degeneracies = 3\n"
    )
    for index in (1, 2, 3):
        config = level / f"c{index:02d}"
        config.mkdir()
        write_poscar(config / "POSCAR")
        write_cif(config / "configuration.cif")
        if index != 3:          # c03 has no OUTCAR: labels are meant to be sparse
            (config / "OUTCAR").write_text(
                outcar([100.0 + index + 0.5 * i for i in range(len(SOD_SYMBOLS))])
            )

    done = subprocess.run(
        [TOOL, "-element", "Li", "-reference", "250.0"],
        cwd=level, capture_output=True, text=True,
    )
    assert done.returncode == 0, done.stderr or done.stdout
    assert (level / "c01" / "ATOMDATA").is_file()
    assert (level / "c02" / "ATOMDATA").is_file()
    assert not (level / "c03" / "ATOMDATA").exists(), "labelled a configuration with no OUTCAR"
    assert "2 configuration(s) labelled, 1 with no OUTCAR" in done.stdout, done.stdout

    body = (level / "c01" / "ATOMDATA").read_text()
    rows = [line for line in body.splitlines() if not line.startswith("#")]
    assert len(rows) == 3, rows
    assert body.startswith("# property: Li isotropic chemical shift (ppm)"), body

    # The result must be readable by the tool that consumes it.
    from pysod.structures import parse_atomdata     # noqa: E402
    parsed = parse_atomdata(body, len(SOD_SYMBOLS), source="test")
    assert sorted(parsed) == [1, 3, 4], sorted(parsed)

    # Existing labels are not overwritten without -force.
    stamp = (level / "c01" / "ATOMDATA").read_text()
    again = subprocess.run(
        [TOOL, "-element", "Li", "-reference", "250.0"],
        cwd=level, capture_output=True, text=True,
    )
    assert again.returncode != 0 and "already exists" in again.stderr, again.stderr
    assert (level / "c01" / "ATOMDATA").read_text() == stamp
    forced = subprocess.run(
        [TOOL, "-element", "Li", "-reference", "300.0", "-force"],
        cwd=level, capture_output=True, text=True,
    )
    assert forced.returncode == 0, forced.stderr
    assert (level / "c01" / "ATOMDATA").read_text() != stamp

    # -show needs no project at all: a reference compound lives outside one.
    shown = subprocess.run(
        [TOOL, "-show", str(level / "c01" / "OUTCAR")],
        cwd=tmp.parent, capture_output=True, text=True,
    )
    assert shown.returncode == 0, shown.stderr
    assert "sigma_iso" in shown.stdout, shown.stdout

print("ok")
