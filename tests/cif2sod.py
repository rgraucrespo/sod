"""cif2sod: the substitution count, and everything it is derived from.

What this tool gets wrong is not a crash.  It is an INSOD that reads perfectly
well and enumerates the wrong composition, because the number of target sites
the symmetry generates in the supercell was off by a multiplicity.  Everything
downstream -- every energy, every Boltzmann weight -- would then be for a
crystal nobody asked about.

So the first and most important check uses real committed data rather than a
fixture: for every example in the repository, the site count this package
derives from that example's own INSOD and SGO must equal the count ``combsod``
itself arrived at, which is on record in the ``supercell.cif`` it wrote.  Twenty
structures, from cubic spinels to rhombohedral perovskites to molecular
frameworks, with vacancy and parent-molecule placeholder species among them.

The rest builds small CIFs and checks what is inferred from them: which occupant
substitutes, how a decimal occupancy becomes a fraction, what happens when the
supercell cannot express it, and which CIFs are refused rather than half
converted.
"""
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

ROOT = Path(sys.argv[1])
sys.path.insert(0, str(ROOT))
TOOL = str(ROOT / "bin" / "sod_cif2sod.sh")

from pysod import cif2sod, insod, symmetry                # noqa: E402
from pysod.cif2sod import Cif2SodError                   # noqa: E402


def run(*args, cwd=None):
    return subprocess.run([TOOL, *args], cwd=cwd, capture_output=True, text=True)


def insod_fields(path: Path) -> dict:
    """The data lines of an INSOD, as read_insod reads them: no blanks, no '#'."""
    lines = [
        text.strip() for text in path.read_text().splitlines()
        if text.strip() and not text.strip().startswith("#")
    ]
    symbols = lines[3].split()
    natsp0 = [int(value) for value in lines[4].split()]
    total = sum(natsp0)
    return {
        "symbols": symbols,
        "natsp0": natsp0,
        "coords": [
            tuple(float(value) for value in lines[5 + index].split())
            for index in range(total)
        ],
        "supercell": tuple(int(value) for value in lines[5 + total].split()),
    }


def supercell_counts(path: Path) -> dict[str, int]:
    """Atoms per species in a combsod-written supercell.cif."""
    counts: dict[str, int] = {}
    started = False
    for line in path.read_text().splitlines():
        if "_atom_site_fract_z" in line:
            started = True
            continue
        fields = line.split()
        if started and len(fields) >= 5:
            counts[fields[1]] = counts.get(fields[1], 0) + 1
    return counts


# ── site counts, against every supercell combsod has written ─────────────────

checked = 0
for example in sorted((ROOT / "examples").glob("example*")):
    files = [example / name for name in ("INSOD", "SGO", "supercell.cif")]
    if not all(path.is_file() for path in files):
        continue
    fields = insod_fields(files[0])
    operators = symmetry.read_sgo(files[1])
    cell = [
        float(value) for value in
        [line.strip() for line in files[0].read_text().splitlines()
         if line.strip() and not line.strip().startswith("#")][1].split()
    ]
    assert not symmetry.incompatible_operators(operators, cell), (
        f"{example.name}: its own SGO is not a symmetry of its own cell, so the "
        "metric check would reject a working project"
    )
    species = [
        index for index, count in enumerate(fields["natsp0"]) for _ in range(count)
    ]
    expansion = symmetry.expand(
        fields["coords"], species, operators, *fields["supercell"]
    )
    # insod_reader strips the @ of a parent-molecule placeholder before the
    # symbol reaches the structure writers, so supercell.cif carries the bare name.
    mine = {
        symbol.lstrip("@"): expansion.counts_supercell[index]
        for index, symbol in enumerate(fields["symbols"])
    }
    assert mine == supercell_counts(files[2]), (
        f"{example.name}: expand() says {mine}, combsod wrote "
        f"{supercell_counts(files[2])}"
    )
    assert not expansion.merged, f"{example.name}: species collided on expansion"
    checked += 1
assert checked >= 15, f"only {checked} examples carried INSOD, SGO and supercell.cif"


# ── CIFs to convert ──────────────────────────────────────────────────────────

SYMOPS_F = [
    "x, y, z", "-x, -y, z", "-x, y, -z", "x, -y, -z",
    "z, x, y", "z, -x, -y", "-z, -x, y", "-z, x, -y",
    "y, z, x", "-y, z, -x", "y, -z, -x", "-y, -z, x",
    "-x, -y, -z", "x, y, -z", "x, -y, z", "-x, y, z",
    "-z, -x, -y", "-z, x, y", "z, x, -y", "z, -x, y",
    "-y, -z, -x", "y, -z, x", "-y, z, x", "y, z, -x",
    "x+1/2, y+1/2, z", "x+1/2, y, z+1/2", "x, y+1/2, z+1/2",
]


def write_cif(path: Path, sites, *, symops=SYMOPS_F, number=225, cell=4.21, extra=""):
    """A CIF carrying *sites* as (label, type, x, y, z, occupancy) rows."""
    lines = [
        "data_test",
        f"_cell_length_a   {cell}", f"_cell_length_b   {cell}",
        f"_cell_length_c   {cell}",
        "_cell_angle_alpha 90.0", "_cell_angle_beta  90.0", "_cell_angle_gamma 90.0",
    ]
    if number is not None:
        lines.append(f"_space_group_IT_number {number}")
    lines.append(extra)
    if symops is not None:
        lines += ["loop_", "_space_group_symop_operation_xyz"]
        lines += [f"'{operator}'" for operator in symops]
    lines += [
        "loop_", "_atom_site_label", "_atom_site_type_symbol",
        "_atom_site_fract_x", "_atom_site_fract_y", "_atom_site_fract_z",
        "_atom_site_occupancy",
    ]
    lines += [" ".join(str(field) for field in site) for site in sites]
    path.write_text("\n".join(lines) + "\n")
    return path


def binary(path: Path, occupancy_a="0.75", occupancy_b="0.25"):
    return write_cif(path, [
        ("Mg1", "Mg2+", 0.0, 0.0, 0.0, occupancy_a),
        ("Ni1", "Ni2+", 0.0, 0.0, 0.0, occupancy_b),
        ("O1", "O2-", 0.5, 0.5, 0.5, "1.0"),
    ])


# The centring translations alone generate the F lattice from these 24 rotations,
# so this cell has four target sites: enough to be checked by hand.
with tempfile.TemporaryDirectory() as raw:
    tmp = Path(raw)
    result = cif2sod.convert(binary(tmp / "a.cif"), (1, 1, 1))
    assert result.target_sites == 4, result.target_sites
    assert result.insod.nsubs == [[1]], result.insod.nsubs
    assert result.exact and result.x_achieved == Fraction(1, 4)
    assert result.insod.symbols == ["Mg", "O"], result.insod.symbols
    assert result.insod.natsp0 == [1, 1]
    # The minority occupant substitutes into the majority's lattice.
    assert result.insod.newsymbols == [["Ni", "Mg"]], result.insod.newsymbols
    assert result.insod.sptarget == [1]

    scaled = cif2sod.convert(tmp / "a.cif", (2, 2, 2))
    assert scaled.target_sites == 32 and scaled.insod.nsubs == [[8]]

    # An SGO derived from the CIF must read back as the operators it came from.
    sgo = tmp / "SGO"
    sgo.write_text(result.sgo_text)
    assert len(symmetry.read_sgo(sgo)) == len(SYMOPS_F)
    assert symmetry.read_sgo(sgo) == [
        symmetry.parse_xyz(text) for text in SYMOPS_F
    ]

    # -substitute names the other occupant; the enumeration is the complement.
    flipped = cif2sod.convert(tmp / "a.cif", (1, 1, 1), substitute="Mg")
    assert flipped.insod.newsymbols == [["Mg", "Ni"]], flipped.insod.newsymbols
    assert flipped.insod.nsubs == [[3]], flipped.insod.nsubs


# ── a decimal occupancy is a fraction written to finite precision ─────────────

with tempfile.TemporaryDirectory() as raw:
    tmp = Path(raw)
    third = cif2sod.convert(
        binary(tmp / "t.cif", "0.667", "0.333"), (1, 1, 1), nearest_x=True
    )
    assert third.composition.x_exact == Fraction(1, 3), third.composition.x_exact
    assert third.target_sites == 4 and not third.exact, "4 sites cannot hold a third"

    twelve = cif2sod.convert(tmp / "t.cif", (3, 1, 1), nearest_x=True)
    assert twelve.target_sites == 12 and twelve.exact, "12 sites can"
    assert twelve.insod.nsubs == [[4]], twelve.insod.nsubs

    # Precision that really does mean 333/1000 is taken at its word.
    precise = cif2sod.convert(
        binary(tmp / "p.cif", "0.667000", "0.333000"), (3, 1, 1), nearest_x=True
    )
    assert precise.composition.x_exact == Fraction(333, 1000), precise.composition.x_exact
    assert not precise.exact


# ── a supercell that cannot express the composition ──────────────────────────

with tempfile.TemporaryDirectory() as raw:
    tmp = Path(raw)
    fifth = binary(tmp / "f.cif", "0.80", "0.20")
    try:
        cif2sod.convert(fifth, (1, 1, 1))
    except Cif2SodError as exc:
        message = str(exc)
        assert "1/5" in message and "-nearestx" in message, message
        assert "1x1x5" in message or "5x1x1" in message, (
            "the error should name a supercell that works:\n" + message
        )
    else:
        raise AssertionError("converted a composition the supercell cannot express")

    nearest = cif2sod.convert(fifth, (1, 1, 1), nearest_x=True)
    assert nearest.insod.nsubs == [[1]] and not nearest.exact
    assert nearest.x_achieved == Fraction(1, 4)
    assert nearest.warnings, "-nearestx should warn about what it settled for"

    exact = cif2sod.convert(fifth, (5, 1, 1))
    assert exact.exact and exact.insod.nsubs == [[4]], exact.insod.nsubs

    # A supercell too small to hold even one substitution is not silently a
    # parent structure.
    dilute = binary(tmp / "d.cif", "0.98", "0.02")
    tiny = cif2sod.convert(dilute, (1, 1, 1), nearest_x=True)
    assert tiny.insod.nsubs == [[0]]
    assert any("0 substitutions" in text for text in tiny.warnings), tiny.warnings


# ── vacancies ────────────────────────────────────────────────────────────────

with tempfile.TemporaryDirectory() as raw:
    tmp = Path(raw)
    vacant = write_cif(tmp / "v.cif", [
        ("Mg1", "Mg2+", 0.0, 0.0, 0.0, "0.875"),
        ("O1", "O2-", 0.5, 0.5, 0.5, "1.0"),
    ])
    result = cif2sod.convert(vacant, (2, 2, 1))
    assert result.target_sites == 16 and result.insod.nsubs == [[2]]
    assert result.insod.symbols == ["Mg", "O"], result.insod.symbols
    assert result.insod.newsymbols == [["%Mg", "Mg"]], result.insod.newsymbols

    # example07's arrangement: atoms substituted into an empty sublattice.
    flipped = cif2sod.convert(vacant, (2, 2, 1), substitute="Mg")
    assert flipped.insod.symbols == ["%Mg", "O"], flipped.insod.symbols
    assert flipped.insod.newsymbols == [["Mg", "%Mg"]], flipped.insod.newsymbols
    assert flipped.insod.nsubs == [[14]], flipped.insod.nsubs

    # A mostly vacant site takes that arrangement by itself: the minority
    # occupant substitutes, and here the minority is the atom.
    sparse = write_cif(tmp / "sparse.cif", [
        ("Mg1", "Mg2+", 0.0, 0.0, 0.0, "0.25"),
        ("O1", "O2-", 0.5, 0.5, 0.5, "1.0"),
    ])
    thin = cif2sod.convert(sparse, (2, 2, 1))
    assert thin.insod.symbols == ["%Mg", "O"], thin.insod.symbols
    assert thin.insod.newsymbols == [["Mg", "%Mg"]], thin.insod.newsymbols
    assert thin.insod.nsubs == [[4]], thin.insod.nsubs


# ── the target is a species, so a shared element needs a placeholder ─────────

with tempfile.TemporaryDirectory() as raw:
    tmp = Path(raw)
    shared = write_cif(tmp / "s.cif", [
        ("Fe1", "Fe3+", 0.125, 0.125, 0.125, "0.75"),
        ("Al1", "Al3+", 0.125, 0.125, 0.125, "0.25"),
        ("Fe2", "Fe3+", 0.5, 0.5, 0.5, "1.0"),
        ("O1", "O2-", 0.254, 0.254, 0.254, "1.0"),
    ], symops=["x, y, z"], number=1, cell=8.4)
    result = cif2sod.convert(shared, (2, 2, 1))
    assert result.insod.nsubs == [[1]], result.insod.nsubs
    assert result.insod.symbols == ["M", "Fe", "O"], result.insod.symbols
    assert result.insod.sptarget == [1], result.insod.sptarget
    assert result.insod.newsymbols == [["Al", "Fe"]], result.insod.newsymbols
    assert any("placeholder" in text for text in result.warnings), result.warnings
    # The placeholder is bookkeeping: genersod writes target atoms from newsymbol.
    assert "M" not in [label for line in result.insod.newsymbols for label in line]


# ── CIFs that are refused rather than half converted ─────────────────────────

with tempfile.TemporaryDirectory() as raw:
    tmp = Path(raw)

    def refuses(path, phrase, sgo=None, **kwargs):
        try:
            cif2sod.convert(path, (2, 2, 2), sgo_path=sgo, **kwargs)
        except Cif2SodError as exc:
            assert phrase in str(exc), f"expected {phrase!r} in:\n{exc}"
        else:
            raise AssertionError(f"converted {path.name}, which should be refused")

    refuses(write_cif(tmp / "ordered.cif", [
        ("Mg1", "Mg2+", 0.0, 0.0, 0.0, "1.0"),
        ("O1", "O2-", 0.5, 0.5, 0.5, "1.0"),
    ]), "no partially occupied site")

    refuses(write_cif(tmp / "ternary.cif", [
        ("Mg1", "Mg2+", 0.0, 0.0, 0.0, "0.5"),
        ("Ni1", "Ni2+", 0.0, 0.0, 0.0, "0.3"),
        ("Co1", "Co2+", 0.0, 0.0, 0.0, "0.2"),
        ("O1", "O2-", 0.5, 0.5, 0.5, "1.0"),
    ]), "binary disorder")

    refuses(write_cif(tmp / "twotargets.cif", [
        ("Mg1", "Mg2+", 0.0, 0.0, 0.0, "0.75"),
        ("Ni1", "Ni2+", 0.0, 0.0, 0.0, "0.25"),
        ("O1", "O2-", 0.5, 0.5, 0.5, "0.5"),
        ("S1", "S2-", 0.5, 0.5, 0.5, "0.5"),
    ]), "multi-target")

    # Two full occupancies on one position: a split site the grouping merged, or
    # occupancies that are simply wrong. Either way not a composition.
    refuses(write_cif(tmp / "overfull.cif", [
        ("Mg1", "Mg2+", 0.0, 0.0, 0.0, "1.0"),
        ("Ni1", "Ni2+", 0.0, 0.0, 0.0, "1.0"),
        ("O1", "O2-", 0.5, 0.5, 0.5, "1.0"),
    ]), "more than one site can hold")

    refuses(write_cif(tmp / "partial_pair.cif", [
        ("Mg1", "Mg2+", 0.0, 0.0, 0.0, "0.5"),
        ("Ni1", "Ni2+", 0.0, 0.0, 0.0, "0.3"),
        ("O1", "O2-", 0.5, 0.5, 0.5, "1.0"),
    ]), "ternary target")

    refuses(binary(tmp / "wrongsub.cif"), "-substitute", substitute="Co")

    # No operator list and no space group number: nothing to derive SGO from.
    refuses(write_cif(tmp / "nosym.cif", [
        ("Mg1", "Mg2+", 0.0, 0.0, 0.0, "0.75"),
        ("Ni1", "Ni2+", 0.0, 0.0, 0.0, "0.25"),
    ], symops=None, number=None), "neither a symmetry operator list")

    # Operators that are not symmetries of the cell's own lattice: the failure
    # that would otherwise run to completion and enumerate a different crystal.
    monoclinic = tmp / "monoclinic.cif"
    write_cif(monoclinic, [
        ("Mg1", "Mg2+", 0.0, 0.0, 0.0, "0.75"),
        ("Ni1", "Ni2+", 0.0, 0.0, 0.0, "0.25"),
    ], symops=None, number=15)
    monoclinic.write_text(
        monoclinic.read_text()
        .replace("_cell_angle_beta  90.0", "_cell_angle_beta  110.0")
        .replace("_cell_length_b   4.21", "_cell_length_b   6.5")
        .replace("_cell_length_c   4.21", "_cell_length_c   7.1")
    )
    refuses(monoclinic, "not symmetries of this cell", sgo=ROOT / "sgo" / "015_c.sgo")

    # The same cell against the setting that does fit is converted.
    fitted = cif2sod.convert(monoclinic, (2, 2, 2), sgo_path=ROOT / "sgo" / "015_b.sgo")
    assert fitted.target_sites > 0

    # With no operator list at all, the library file is chosen and said so.
    from_library = cif2sod.convert(monoclinic, (2, 2, 2), nearest_x=True)
    assert "sgo/015" in from_library.sgo_source, from_library.sgo_source
    assert any("no operator list" in note for note in from_library.notes), from_library.notes


# ── the primitive cell of a centred lattice ──────────────────────────────────

# The library carries both settings of 81 space groups, so it can check the
# derivation against itself: reduce each conventional operator file and compare.

def _representative_cell(number):
    """A generic cell of the right crystal system, distinct wherever allowed."""
    if number <= 2:   return (5.1, 6.3, 7.2, 88.0, 103.0, 97.0)
    if number <= 15:  return (5.1, 6.3, 7.2, 90.0, 103.0, 90.0)
    if number <= 74:  return (5.1, 6.3, 7.2, 90.0, 90.0, 90.0)
    if number <= 142: return (5.1, 5.1, 7.2, 90.0, 90.0, 90.0)
    if number <= 194: return (5.1, 5.1, 7.2, 90.0, 90.0, 120.0)
    return (5.1, 5.1, 5.1, 90.0, 90.0, 90.0)


def _rotation_invariants(operators):
    """Trace and determinant of each rotation: equal for any basis of one group."""
    from collections import Counter

    def determinant(r):
        return (r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1])
                - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
                + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0]))

    return Counter(
        (sum(o.rotation[i][i] for i in range(3)), determinant(o.rotation))
        for o in operators
    )


checked = exact = 0
for library in sorted((ROOT / "sgo").glob("*_primitive.sgo")):
    number = int(library.name.split("_")[0])
    conventional = ROOT / "sgo" / f"{number:03d}.sgo"
    if not conventional.is_file():
        continue
    cell = _representative_cell(number)
    derived = symmetry.to_primitive(symmetry.read_sgo(conventional), cell)
    shipped = symmetry.read_sgo(library)

    assert len(derived.operators) == len(shipped), (
        f"{library.name}: derived {len(derived.operators)} operators, "
        f"library has {len(shipped)}"
    )
    # A primitive basis is not unique, so the operator *matrices* may legitimately
    # differ between two valid bases; trace and determinant may not.
    assert _rotation_invariants(derived.operators) == _rotation_invariants(shipped), (
        f"{library.name}: the derived operators are not the same group"
    )
    assert not symmetry.incompatible_operators(derived.operators, derived.cell), (
        f"{library.name}: derived operators are not symmetries of the derived cell"
    )
    if {o.rotation for o in derived.operators} == {o.rotation for o in shipped}:
        exact += 1
    checked += 1
assert checked >= 75, f"only {checked} primitive settings checked"
assert exact >= 30, f"only {exact} reproduced the library basis exactly"

# The F-centred cubic case, where the conventional answer is unambiguous and is
# what example11 uses: a/sqrt(2) at 60 degrees, and the library's own operators.
cubic = symmetry.to_primitive(
    symmetry.read_sgo(ROOT / "sgo" / "225.sgo"), (4.1588,) * 3 + (90.0, 90.0, 90.0)
)
assert cubic.centrings == 4, cubic.centrings
assert len(cubic.operators) == 48, len(cubic.operators)
for length in cubic.cell[:3]:
    assert abs(length - 4.1588 / 2 ** 0.5) < 1e-6, cubic.cell
for angle in cubic.cell[3:]:
    assert abs(angle - 60.0) < 1e-6, cubic.cell
assert {o.rotation for o in cubic.operators} == {
    o.rotation for o in symmetry.read_sgo(ROOT / "sgo" / "225_primitive.sgo")
}

# Body-centred cubic keeps its own convention (109.47 degrees), which an
# acute-angle preference alone would have got wrong.
bcc = symmetry.to_primitive(
    symmetry.read_sgo(ROOT / "sgo" / "229.sgo"), (5.1,) * 3 + (90.0, 90.0, 90.0)
)
for angle in bcc.cell[3:]:
    assert abs(angle - 109.4712) < 1e-3, bcc.cell

# The reduction must not depend on the order the operators arrive in.
shuffled = list(reversed(symmetry.read_sgo(ROOT / "sgo" / "225.sgo")))
again = symmetry.to_primitive(shuffled, (4.1588,) * 3 + (90.0, 90.0, 90.0))
assert [round(v, 9) for v in again.cell] == [round(v, 9) for v in cubic.cell], (
    "the primitive cell changed when the operators were reordered"
)

# An already-primitive cell has nothing to remove, and says so.
try:
    symmetry.to_primitive(
        symmetry.read_sgo(ROOT / "sgo" / "221.sgo"), (5.1,) * 3 + (90.0,) * 3
    )
except symmetry.SymmetryError as exc:
    assert "already primitive" in str(exc), exc
else:
    raise AssertionError("reduced a primitive cell")


# ── -primitive and -range end to end ─────────────────────────────────────────

with tempfile.TemporaryDirectory() as raw:
    tmp = Path(raw)
    # Rock salt with a disordered cation site: the alpha-Li2TiO3 problem.
    rocksalt = write_cif(tmp / "rs.cif", [
        ("Li1", "Li1+", 0.0, 0.0, 0.0, "0.6667"),
        ("Ti1", "Ti4+", 0.0, 0.0, 0.0, "0.3333"),
        ("O1", "O2-", 0.5, 0.5, 0.5, "1.0"),
    ], symops=SYMOPS_F, cell=4.1588)

    # The conventional F cell holds four cations, so the same multipliers cost
    # four times as many atoms -- which is the reason -primitive exists.
    conventional = cif2sod.convert(rocksalt, (1, 1, 1), nearest_x=True)
    assert conventional.target_sites == 4, conventional.target_sites

    reduced = cif2sod.convert(rocksalt, (3, 3, 3), primitive=True, levels=True)
    # One cation and one anion per primitive cell, so 27 target sites in 3x3x3.
    assert reduced.target_sites == 27, reduced.target_sites
    assert reduced.insod_nsubs == 9, reduced.insod_nsubs
    assert reduced.x_achieved == Fraction(1, 3), reduced.x_achieved
    assert reduced.exact
    for length in reduced.insod.cell[:3]:
        assert abs(length - 4.1588 / 2 ** 0.5) < 1e-4, reduced.insod.cell
    # -range writes the recursive form, which is what makes n09 tractable.
    assert reduced.insod.nsubs == [["0:9"]], reduced.insod.nsubs
    assert any("primitive cell" in note for note in reduced.notes), reduced.notes

    # Without -range the same conversion writes the bare count.
    single = cif2sod.convert(rocksalt, (3, 3, 3), primitive=True)
    assert single.insod.nsubs == [[9]], single.insod.nsubs

    # The rendered INSOD must carry the range through to the file.
    assert "\n0:9\n" in insod.render(reduced.insod)


# ── the wrapper: files written, and never overwritten by accident ────────────

with tempfile.TemporaryDirectory() as raw:
    tmp = Path(raw)
    source = binary(tmp / "w.cif")
    out = tmp / "project"

    done = run(str(source), "-supercell", "2", "2", "2", "-out", str(out))
    assert done.returncode == 0, done.stderr or done.stdout
    assert (out / "INSOD").is_file() and (out / "SGO").is_file()
    assert "8 of 32" in done.stdout, done.stdout

    fields = insod_fields(out / "INSOD")
    assert fields["symbols"] == ["Mg", "O"] and fields["supercell"] == (2, 2, 2)

    stamp = (out / "INSOD").read_text()
    again = run(str(source), "-supercell", "1", "1", "1", "-out", str(out))
    assert again.returncode != 0, "overwrote an existing INSOD"
    assert (out / "INSOD").read_text() == stamp, "clobbered the file it refused"

    forced = run(str(source), "-supercell", "1", "1", "1", "-out", str(out), "-force")
    assert forced.returncode == 0, forced.stderr
    assert insod_fields(out / "INSOD")["supercell"] == (1, 1, 1)

    # The default exits on a composition it cannot express; -nearestx does not.
    fifth = binary(tmp / "x.cif", "0.80", "0.20")
    stopped = run(str(fifth), "-supercell", "1", "1", "1", "-out", str(tmp / "p2"))
    assert stopped.returncode != 0 and not (tmp / "p2" / "INSOD").exists()
    assert "1/5" in stopped.stderr, stopped.stderr

    went = run(str(fifth), "-supercell", "1", "1", "1", "-out", str(tmp / "p3"),
               "-nearestx")
    assert went.returncode == 0, went.stderr
    assert "Warning" in went.stderr, went.stderr

    # -q silences the progress report but not the caveat.
    quiet = run(str(fifth), "-supercell", "1", "1", "1", "-out", str(tmp / "p4"),
                "-nearestx", "-q")
    assert quiet.returncode == 0, quiet.stderr
    assert quiet.stdout.strip() == "", quiet.stdout
    assert "Warning" in quiet.stderr, quiet.stderr

    missing = run(str(tmp / "absent.cif"), "-supercell", "1", "1", "1")
    assert missing.returncode != 0 and "not found" in missing.stderr

print("ok")
