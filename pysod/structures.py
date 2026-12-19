"""Structures, sparse per-atom labels, and their identity.

Shared by sod_mace_trainlocal (which reads the labels) and
sod_mace_confselect (which only needs the structures).

Everything here answers one question: *which atom does this number belong to?*
An ``ATOMDATA`` row names an atom by its 1-based position in the associated
structure's atom ordering, so the whole tool rests on that ordering being the
one SOD wrote.  ``src/structwriters.f90`` guarantees it -- ``sw_write_cif_p1``
and ``sw_write_poscar`` both emit the ``coords``/``sym_arr`` order genersod
built -- but a structure file can still reach us through a reader that expands
symmetry, drops a partially occupied site, or sorts by element, and any of
those would silently attach every label to the wrong atom.

So structures are validated against the raw file rather than trusted: the
number of rows in the CIF ``_atom_site_`` loop, or the sum of the POSCAR
species counts, must equal the number of atoms the reader returned.  Anything
ambiguous is rejected with an explanation instead of being remapped.
"""

from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass
from pathlib import Path

import pysod.paths as sodpaths

LABELS_FILE = "ATOMDATA"
PREDICTIONS_FILE = "ATOMDATA_PRED"


class TrainLocalError(Exception):
    """Raised when an input file breaks the label/structure contract."""


# ── digests ───────────────────────────────────────────────────────────────────
# A pathname is not an identity: the same nXX/cYY/relaxed.cif can hold different
# bytes after a rerun, and a saved model has to be able to say which bytes it was
# fitted on.  Nothing in the repository hashed anything before this.


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path | str, chunk: int = 1 << 20) -> str:
    """Digest a file without reading it whole -- checkpoints are ~100 MB."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while True:
            block = handle.read(chunk)
            if not block:
                break
            digest.update(block)
    return digest.hexdigest()


# ── ATOMDATA ──────────────────────────────────────────────────────────────────

# An index must be a whole number: '3.0' names no atom, and accepting it would
# invite '3.5'.  A value may carry a Fortran D exponent, which is what a SOD
# user's own post-processing is likely to emit.
INDEX_RE = re.compile(r"^[+-]?[0-9]+$")
VALUE_RE = re.compile(
    r"^[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eEdD][+-]?[0-9]+)?$"
)


@dataclass(frozen=True)
class LabelSet:
    """The labels of one configuration, keyed by 1-based atom index."""

    path: Path
    digest: str
    values: dict[int, float]

    def __len__(self) -> int:
        return len(self.values)


def parse_atomdata(
    text: str, natoms: int | None, *, source: str
) -> dict[int, float]:
    """Parse ATOMDATA text into ``{1-based atom index: value}``.

    Row order is free, blank lines and ``#`` comments (whole-line or trailing)
    are ignored, and a value of exactly zero is a label like any other.  Every
    rejection names the file and line, because the caller is looking at a tree
    of hundreds of configuration directories.

    ``natoms`` bounds the index, and is what makes a label pointing past the end
    of the structure an error rather than a silent extra row.  ``None`` drops
    only that upper bound, for a caller that is reading a file this package
    wrote and has no structure in hand -- atomdata2peaks, which needs the values
    and their order and nothing else.  Every other check still applies.
    """
    values: dict[int, float] = {}
    first_seen: dict[int, int] = {}

    for number, raw in enumerate(text.splitlines(), start=1):
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        fields = line.split()
        if len(fields) != 2:
            raise TrainLocalError(
                f"{source}: line {number}: expected 2 fields "
                f"(atom_index property_value), got {len(fields)}: {raw.strip()!r}"
            )

        index_text, value_text = fields
        if not INDEX_RE.match(index_text):
            raise TrainLocalError(
                f"{source}: line {number}: atom index must be a whole number, "
                f"got {index_text!r}"
            )
        index = int(index_text)
        if index < 1:
            raise TrainLocalError(
                f"{source}: line {number}: atom index {index} is outside "
                "1..N (indices are 1-based)"
            )
        if natoms is not None and index > natoms:
            raise TrainLocalError(
                f"{source}: line {number}: atom index {index} is outside "
                f"1..{natoms} (the structure has {natoms} atoms)"
            )
        if index in first_seen:
            raise TrainLocalError(
                f"{source}: line {number}: atom index {index} is already "
                f"labelled on line {first_seen[index]}"
            )

        if not VALUE_RE.match(value_text):
            raise TrainLocalError(
                f"{source}: line {number}: property value must be a finite "
                f"number, got {value_text!r}"
            )
        # The regex already excludes nan/inf spellings; float() cannot overflow
        # to infinity here for any literal short enough to be meant seriously,
        # but an explicit check costs nothing and documents the requirement.
        value = float(value_text.replace("D", "E").replace("d", "e"))
        if value != value or value in (float("inf"), float("-inf")):
            raise TrainLocalError(
                f"{source}: line {number}: property value is not finite: "
                f"{value_text!r}"
            )

        values[index] = value
        first_seen[index] = number

    return dict(sorted(values.items()))


def read_atomdata(
    path: Path, natoms: int | None, *, context: str = ""
) -> LabelSet:
    """Read one ATOMDATA file.  The caller decides what a missing file means."""
    path = Path(path)
    raw = path.read_bytes()
    source = f"{context}/{path.name}" if context else str(path)
    try:
        text = raw.decode()
    except UnicodeDecodeError as exc:
        raise TrainLocalError(f"{source}: not a text file ({exc})") from None
    return LabelSet(
        path=path,
        digest=sha256_bytes(raw),
        values=parse_atomdata(text, natoms, source=source),
    )


# ── structures ────────────────────────────────────────────────────────────────

# sodpaths maps a FILER value to a filename and an ASE format.  A user may point
# at something else entirely (-structure CONTCAR, -structure relaxed.cif), and an
# extensionless name that is not POSCAR must not be guessed at: reading a CONTCAR
# as CIF is exactly the silent misread this module exists to prevent.
VASP_NAMES = ("POSCAR", "CONTCAR")


def structure_format(filename: str, explicit: str | None = None) -> str:
    """ASE format for a structure filename, or an error asking to be told."""
    if explicit:
        if explicit not in set(sodpaths.FILER_ASE_FORMAT.values()):
            supported = ", ".join(sorted(set(sodpaths.FILER_ASE_FORMAT.values())))
            raise TrainLocalError(
                f"unsupported structure format {explicit!r}. Supported: {supported}"
            )
        return explicit

    name = Path(filename).name
    suffix = Path(name).suffix.lower()
    if suffix == ".cif":
        return "cif"
    if suffix == ".vasp" or name in VASP_NAMES:
        return "vasp"
    # relaxed_POSCAR, POSCAR.relaxed and friends: SOD's own relaxed-geometry
    # names for a VASP input, per relaxed_filename() in mace/run.py.
    if any(part in VASP_NAMES for part in re.split(r"[._-]", name)):
        return "vasp"
    raise TrainLocalError(
        f"cannot tell the format of structure file {name!r} from its name.\n"
        "       Use -format cif or -format vasp to say which it is."
    )


@dataclass(frozen=True)
class Structure:
    """A validated structure and the identity of the bytes it came from."""

    path: Path
    fmt: str
    atoms: object          # ase.Atoms; typed loosely so ASE stays a soft import
    digest: str
    symbols: tuple[str, ...]
    numbers: tuple[int, ...]

    def __len__(self) -> int:
        return len(self.symbols)


def _check_cif_occupancy(block, source: str) -> None:
    """Reject a partially occupied or explicitly disordered CIF.

    Version 1 supports fully occupied, explicitly enumerated P1 structures.  A
    site shared between two species is a disorder model, not a configuration,
    and SOD's whole point is that the configuration is already resolved.
    """
    if "_atom_site_occupancy" in block:
        bad = [
            (i + 1, value)
            for i, value in enumerate(block["_atom_site_occupancy"])
            if abs(float(value) - 1.0) > 1e-6
        ]
        if bad:
            row, value = bad[0]
            raise TrainLocalError(
                f"{source}: site {row} has occupancy {value}; only fully "
                f"occupied structures are supported ({len(bad)} partial site(s)).\n"
                "       A configuration structure must name one species per site."
            )
    if "_atom_site_disorder_group" in block:
        raise TrainLocalError(
            f"{source}: _atom_site_disorder_group is present; a disordered CIF "
            "has no well-defined atom order."
        )


def _check_cif(path: Path, atoms, source: str) -> list[str]:
    """Validate a CIF against the one-row-per-atom contract; return file symbols.

    The decisive test is arithmetic: if ASE returned more atoms than the
    ``_atom_site_`` loop has rows, it expanded symmetry, and every index in the
    ATOMDATA would be meaningless.  Occupancies and disorder groups are checked
    too, because a site the reader quietly dropped shifts every later index.
    """
    from ase.io import cif as ase_cif

    blocks = list(ase_cif.parse_cif(str(path)))
    if len(blocks) != 1:
        raise TrainLocalError(
            f"{source}: contains {len(blocks)} data blocks; a configuration "
            "structure must hold exactly one."
        )
    block = blocks[0]

    rows = None
    for tag in ("_atom_site_type_symbol", "_atom_site_label", "_atom_site_fract_x"):
        if tag in block:
            rows = len(block[tag])
            break
    if rows is None:
        raise TrainLocalError(f"{source}: no _atom_site_ loop found.")

    # Occupancy first: two half-occupied sites merge into one atom, so the row
    # count would fire next and blame symmetry expansion for a disorder problem.
    _check_cif_occupancy(block, source)

    if rows != len(atoms):
        raise TrainLocalError(
            f"{source}: the _atom_site_ loop has {rows} rows but the reader "
            f"returned {len(atoms)} atoms.\n"
            "       This CIF is not an explicit P1 list -- symmetry was expanded, "
            "or sites were dropped.\n"
            "       ATOMDATA indices refer to the structure's atom order, which "
            "such a file does not define. Supply a P1 CIF with one row per atom."
        )

    symbols = block.get("_atom_site_type_symbol")
    if symbols is None:
        symbols = block.get("_atom_site_label")
    return [str(value) for value in symbols]


def _poscar_symbols(path: Path, source: str) -> list[str]:
    """Expand a POSCAR/CONTCAR species header into one symbol per atom.

    Read before ASE gets the file: a VASP 4 POSCAR names no species, and the
    element of every label comes from the structure, so ASE's fallback of
    hunting for a sibling POTCAR must not be allowed to decide it for us.
    """
    lines = path.read_text().splitlines()
    if len(lines) < 8:
        raise TrainLocalError(f"{source}: too short to be a POSCAR.")
    species = lines[5].split()
    if not species or any(token.lstrip("+-").isdigit() for token in species):
        raise TrainLocalError(
            f"{source}: line 6 does not name the species: {lines[5]!r}\n"
            "       This looks like a VASP 4 POSCAR. The element of each label "
            "comes from the structure,\n"
            "       so the species must be named in the file itself."
        )
    try:
        counts = [int(token) for token in lines[6].split()]
    except ValueError:
        raise TrainLocalError(
            f"{source}: line 7 is not a list of species counts: {lines[6]!r}"
        ) from None
    if len(counts) != len(species):
        raise TrainLocalError(
            f"{source}: {len(species)} species named but {len(counts)} counts given."
        )
    expanded: list[str] = []
    for symbol, count in zip(species, counts):
        expanded.extend([symbol] * count)
    return expanded


def _check_poscar(path: Path, atoms, source: str) -> list[str]:
    """Validate a POSCAR/CONTCAR against the atoms ASE returned."""
    expanded = _poscar_symbols(path, source)
    if len(expanded) != len(atoms):
        raise TrainLocalError(
            f"{source}: species counts sum to {len(expanded)} but the reader "
            f"returned {len(atoms)} atoms."
        )
    return expanded


# ── reading a structure without ase ──────────────────────────────────────────
#
# read_structure above returns an ase Atoms, which is what the machine-learning
# tools want. sod2cif wants coordinates and a cell and must keep running under a
# bare python3, so it reads the same files with the stdlib: pysod.cif for a CIF,
# and the POSCAR header parsing that is already here for a VASP file.


@dataclass(frozen=True)
class Fractional:
    """A structure as a cell and fractional coordinates, in file order."""

    path: Path
    cell: tuple                     # a, b, c, alpha, beta, gamma
    symbols: list[str]
    coords: list[tuple[float, float, float]]

    def __len__(self) -> int:
        return len(self.coords)


def _solve3(matrix, vector) -> tuple[float, float, float]:
    """One 3x3 solve by Cramer's rule: enough for a Cartesian-to-fractional."""
    def determinant(m):
        return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
                - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))

    base = determinant(matrix)
    if abs(base) < 1.0e-30:
        raise TrainLocalError("cell vectors are linearly dependent")
    out = []
    for column in range(3):
        replaced = [
            [vector[row] if index == column else matrix[row][index]
             for index in range(3)]
            for row in range(3)
        ]
        out.append(determinant(replaced) / base)
    return tuple(out)


def _cell_from_vectors(vectors) -> tuple:
    """a, b, c, alpha, beta, gamma from three lattice vectors."""
    import math

    lengths = [math.sqrt(sum(value * value for value in row)) for row in vectors]
    angles = []
    for i, j in ((1, 2), (0, 2), (0, 1)):
        dot = sum(vectors[i][k] * vectors[j][k] for k in range(3))
        cosine = dot / (lengths[i] * lengths[j])
        angles.append(math.degrees(math.acos(max(-1.0, min(1.0, cosine)))))
    return (*lengths, *angles)


def _read_cif_fractional(path: Path, source: str) -> Fractional:
    """A P1 CIF as cell and fractional coordinates, in the order it lists them."""
    from pysod import cif as cifread, symmetry as symmetry_mod

    block = cifread.read(path)
    try:
        cell = tuple(
            cifread.number(block.get(f"_cell_length_{axis}"), f"_cell_length_{axis}")
            for axis in "abc"
        ) + tuple(
            cifread.number(block.get(f"_cell_angle_{angle}"), f"_cell_angle_{angle}")
            for angle in ("alpha", "beta", "gamma")
        )
    except (cifread.CifError, TypeError, ValueError) as exc:
        raise TrainLocalError(f"{source}: cannot read the cell ({exc}).") from None

    operators = symmetry_mod.operators_from_cif(block)
    if operators is not None and len(operators) > 1:
        raise TrainLocalError(
            f"{source}: this CIF carries {len(operators)} symmetry operators, so "
            "its atom list is an asymmetric unit rather than the configuration.\n"
            "       A relaxed configuration is P1; expanding symmetry here would "
            "attach every displacement to the wrong site."
        )

    loop = block.loop_with("_atom_site_fract_x")
    if loop is None:
        raise TrainLocalError(f"{source}: no _atom_site_fract_ loop.")
    tags, rows = loop
    columns = [block.column(tags, rows, f"_atom_site_fract_{axis}") for axis in "xyz"]
    if any(column is None for column in columns):
        raise TrainLocalError(f"{source}: the atom loop lacks a fractional column.")
    symbols = (block.column(tags, rows, "_atom_site_type_symbol")
               or block.column(tags, rows, "_atom_site_label") or [])

    # The same rule _check_cif_occupancy applies on the ase path, checked here
    # against pysod.cif's own block: a partially occupied site is a disorder
    # model, and SOD's whole point is that a configuration has already resolved
    # it. One row per site, one species per row, or the atom order means nothing.
    occupancies = block.column(tags, rows, "_atom_site_occupancy")
    if occupancies:
        for index, value in enumerate(occupancies):
            try:
                occupancy = cifread.number(value, "_atom_site_occupancy")
            except cifread.CifError:
                continue
            if abs(occupancy - 1.0) > 1.0e-6:
                raise TrainLocalError(
                    f"{source}: site {index + 1} has occupancy {occupancy}; a "
                    "configuration structure names one species per site.\n"
                    "       This looks like a disorder model rather than a "
                    "relaxed configuration."
                )
    if block.column(tags, rows, "_atom_site_disorder_group"):
        raise TrainLocalError(
            f"{source}: _atom_site_disorder_group is present; a disordered CIF "
            "has no well-defined atom order."
        )
    coords = []
    for index in range(len(rows)):
        try:
            coords.append(tuple(
                cifread.number(columns[axis][index], "_atom_site_fract")
                for axis in range(3)
            ))
        except cifread.CifError as exc:
            raise TrainLocalError(f"{source}: atom {index + 1}: {exc}") from None
    return Fractional(path=path, cell=cell,
                      symbols=[_element(symbol) for symbol in symbols],
                      coords=coords)


def _element(symbol: str) -> str:
    """``Fe1`` -> ``Fe``: a label with its number, as SOD and ase both write."""
    return "".join(character for character in str(symbol).strip()
                   if character.isalpha()) or str(symbol).strip()


def _read_poscar_fractional(path: Path, source: str) -> Fractional:
    """A POSCAR/CONTCAR as cell and fractional coordinates, in file order."""
    lines = path.read_text().splitlines()
    symbols = _poscar_symbols(path, source)
    try:
        scale = float(lines[1].split()[0])
        vectors = [[float(value) for value in lines[2 + k].split()[:3]]
                   for k in range(3)]
    except (IndexError, ValueError) as exc:
        raise TrainLocalError(f"{source}: cannot read the cell ({exc}).") from None
    if scale < 0.0:
        # VASP's convention: a negative scale is the volume the cell should
        # have, so the scale factor is the cube root of the ratio.
        determinant = (
            vectors[0][0] * (vectors[1][1] * vectors[2][2] - vectors[1][2] * vectors[2][1])
            - vectors[0][1] * (vectors[1][0] * vectors[2][2] - vectors[1][2] * vectors[2][0])
            + vectors[0][2] * (vectors[1][0] * vectors[2][1] - vectors[1][1] * vectors[2][0])
        )
        if abs(determinant) < 1.0e-30:
            raise TrainLocalError(f"{source}: the cell vectors span no volume.")
        scale = (abs(scale) / abs(determinant)) ** (1.0 / 3.0)
    vectors = [[value * scale for value in row] for row in vectors]

    start = 7
    mode = lines[start].strip().lower() if len(lines) > start else ""
    if mode.startswith("s"):                     # selective dynamics
        start += 1
        mode = lines[start].strip().lower() if len(lines) > start else ""
    if not mode:
        raise TrainLocalError(f"{source}: no Direct/Cartesian line.")
    cartesian = mode.startswith("c") or mode.startswith("k")
    start += 1

    coords = []
    for index in range(len(symbols)):
        try:
            values = [float(value) for value in lines[start + index].split()[:3]]
        except (IndexError, ValueError) as exc:
            raise TrainLocalError(
                f"{source}: atom {index + 1} of {len(symbols)} is missing or "
                f"unreadable ({exc})."
            ) from None
        if cartesian:
            values = list(_solve3(
                [[vectors[row][axis] for row in range(3)] for axis in range(3)],
                values,
            ))
        coords.append(tuple(values))
    return Fractional(path=path, cell=_cell_from_vectors(vectors),
                      symbols=symbols, coords=coords)


def read_fractional(path: Path | str, fmt: str | None = None, *,
                    context: str = "") -> Fractional:
    """Read a structure as a cell and fractional coordinates, without ase.

    The format follows the filename as it does for :func:`read_structure`, so
    ``relaxed.cif`` and ``CONTCAR`` both work and nothing has to be told which
    is which.  Atom order is the file's, because that is the contract the whole
    geometry average rests on: ``genersod`` writes one atom per supercell site,
    in site order, and every relaxer in this repository preserves it.
    """
    path = Path(path)
    source = context or str(path)
    kind = structure_format(path.name, fmt)
    if kind == "cif":
        return _read_cif_fractional(path, source)
    return _read_poscar_fractional(path, source)


def read_structure(path: Path | str, fmt: str, *, context: str = "") -> Structure:
    """Read and validate one configuration structure.

    Lattice vectors and periodicity are preserved untouched: a site-centred
    property depends on the periodic environment, so the cell is not
    standardised, reduced, or replaced by a cluster.
    """
    from ase.io import read as ase_read

    path = Path(path)
    source = f"{context}/{path.name}" if context else str(path)
    if not path.is_file():
        raise TrainLocalError(f"{source}: structure file not found: {path}")

    if fmt == "vasp":
        _poscar_symbols(path, source)          # a clear error before ASE guesses
    try:
        atoms = ase_read(str(path), format=fmt)
    except Exception as exc:                       # ASE raises many types
        raise TrainLocalError(f"{source}: could not read as {fmt}: {exc}") from None
    if isinstance(atoms, list):
        raise TrainLocalError(
            f"{source}: contains several structures; a configuration file must "
            "hold exactly one."
        )
    if len(atoms) == 0:
        raise TrainLocalError(f"{source}: contains no atoms.")

    if fmt == "cif":
        file_symbols = _check_cif(path, atoms, source)
    elif fmt == "vasp":
        file_symbols = _check_poscar(path, atoms, source)
    else:                                          # pragma: no cover - guarded above
        raise TrainLocalError(f"{source}: unsupported format {fmt!r}")

    read_symbols = list(atoms.get_chemical_symbols())
    mismatch = [
        (i + 1, a, b)
        for i, (a, b) in enumerate(zip(file_symbols, read_symbols))
        if a != b
    ]
    if mismatch:
        row, in_file, as_read = mismatch[0]
        raise TrainLocalError(
            f"{source}: atom {row} is {in_file!r} in the file but {as_read!r} "
            f"after reading ({len(mismatch)} atom(s) differ).\n"
            "       The reader reordered or relabelled the structure, so "
            "ATOMDATA indices would not match."
        )

    return Structure(
        path=path,
        fmt=fmt,
        atoms=atoms,
        digest=sha256_file(path),
        symbols=tuple(read_symbols),
        numbers=tuple(int(z) for z in atoms.get_atomic_numbers()),
    )


# ── configuration discovery ───────────────────────────────────────────────────


@dataclass(frozen=True)
class ConfigRef:
    """One nXX/cYY directory, before anything in it has been read."""

    level: str
    index: int
    directory: Path
    rel: str
    structure: Path
    labels: Path

    def group(self, group_by: str) -> str:
        """Validation group: the configuration, or the whole composition level.

        The unit of independent validation is never the atom.  One DFT
        calculation returns the property for every target atom in a
        configuration at once, so those atoms share a calculation and are not
        independent samples of anything.
        """
        if group_by == "composition":
            return self.level
        return self.rel


def discover(
    root: Path,
    levels: list[Path],
    structure_name: str,
    labels_name: str = LABELS_FILE,
) -> list[ConfigRef]:
    """Every cYY/ under the selected levels, in level then index order.

    Zero padding of cYY varies with the configuration count, which
    ``sodpaths.config_dirs`` already handles by parsing the digits rather than
    assuming a width.
    """
    refs: list[ConfigRef] = []
    for level in levels:
        for index, directory in sodpaths.config_dirs(level):
            refs.append(
                ConfigRef(
                    level=level.name,
                    index=index,
                    directory=directory,
                    rel=f"{level.name}/{directory.name}",
                    structure=directory / structure_name,
                    labels=directory / labels_name,
                )
            )
    return refs


# ── labelled samples ──────────────────────────────────────────────────────────


@dataclass(frozen=True)
class Sample:
    """One labelled atom, with everything needed to trace it back to its source."""

    rel: str
    level: str
    group: str
    atom_index: int        # 1-based, as written in ATOMDATA
    number: int
    symbol: str
    value: float
    structure_file: str
    structure_digest: str
    label_file: str


def samples_from(
    ref: ConfigRef,
    structure: Structure,
    labels: LabelSet,
    *,
    group_by: str,
    elements: set[str] | None = None,
) -> tuple[list[Sample], list[Sample]]:
    """Turn one configuration's labels into samples.

    Returns ``(kept, excluded)``.  Labels whose element falls outside an
    explicit filter are returned separately rather than dropped, so the run can
    report how many were set aside and for which elements -- a label that
    vanishes without being counted is how a dataset quietly shrinks.
    """
    kept: list[Sample] = []
    excluded: list[Sample] = []
    for atom_index, value in labels.values.items():
        symbol = structure.symbols[atom_index - 1]
        sample = Sample(
            rel=ref.rel,
            level=ref.level,
            group=ref.group(group_by),
            atom_index=atom_index,
            number=structure.numbers[atom_index - 1],
            symbol=symbol,
            value=value,
            structure_file=structure.path.name,
            structure_digest=structure.digest,
            label_file=str(labels.path),
        )
        if elements is not None and symbol not in elements:
            excluded.append(sample)
        else:
            kept.append(sample)
    return kept, excluded
