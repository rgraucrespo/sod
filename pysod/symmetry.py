"""Symmetry operators, site orbits, and the SGO file.

SOD's ``SGO`` is the matrix-vector form of the space-group operators for the
unit cell the INSOD describes: a title line, then for each operator its index
followed by three rows of ``m11 m12 m13 t1``, terminated by a lone ``0``.
``combsod`` reads it with a list-directed read, so the column alignment in
``sgo/*.sgo`` is for human eyes only.

Two jobs live here.

**Writing an SGO from a CIF.**  A CIF's ``_space_group_symop_operation_xyz`` loop
is the same information in ``x, y, z`` notation, and for the cell the CIF itself
gives.  Deriving SGO from it sidesteps the problem that makes the ``sgo/``
library awkward to use automatically: a space-group *number* does not determine
the operators, because origin choice, monoclinic unique axis and the
rhombohedral/hexagonal setting each give a different valid set -- which is why
the library carries ``227_1`` and ``227_2``, ``015_b`` and ``015_c``,
``146`` and ``146_primitive``.  The CIF's own list is unambiguous, and it is the
list its own coordinates were written against.

**Counting the sites of a species in the supercell**, which is what fixes the
substitution counts a composition needs.  This has to agree with ``combsod``
exactly -- a count that is right in principle but off by one against the program
that will read the INSOD is worse than no count at all -- so ``expand`` is a
deliberate transcription of ``build_supercell`` in ``src/combsod.f90``, down to
its tolerances and its dedupe order.  See the comment there.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from fractions import Fraction
from pathlib import Path

# Transcribed from src/combsod.f90 and src/ccf.f90.  tol0 is compared against a
# *squared* fractional distance, and tol1 is the snap that sends a coordinate
# just below 1 back to 0.
TOL0 = 0.001
TOL1 = 0.0001


class SymmetryError(ValueError):
    """Raised for an operator list that cannot be read or used."""


@dataclass(frozen=True)
class SymOp:
    """One space-group operator: an integer rotation and a translation."""

    rotation: tuple[tuple[int, int, int], ...]
    translation: tuple[float, float, float]

    def apply(self, coord) -> tuple[float, float, float]:
        return tuple(
            sum(self.rotation[i][j] * coord[j] for j in range(3)) + self.translation[i]
            for i in range(3)
        )


def cc(x: float) -> float:
    """Fold a fractional coordinate into [0, 1), as ``cc`` in src/ccf.f90 does."""
    value = x - math.floor(x)
    if value > 1.0 - TOL1:
        value = 0.0
    return value


def _ratio(text: str, source: str) -> float:
    """``1/2``, ``0.5`` or ``2`` as a float."""
    text = text.strip()
    if not text:
        raise SymmetryError(f"empty term in symmetry operator {source!r}")
    if "/" in text:
        top, _, bottom = text.partition("/")
        try:
            return float(top) / float(bottom)
        except (ValueError, ZeroDivisionError):
            raise SymmetryError(f"could not read {text!r} in operator {source!r}") from None
    try:
        return float(text)
    except ValueError:
        raise SymmetryError(f"could not read {text!r} in operator {source!r}") from None


def _component(text: str, source: str) -> tuple[list[int], float]:
    """One ``-x+1/2`` component into its integer row and its translation."""
    row = [0, 0, 0]
    shift = 0.0
    body = text.replace(" ", "").replace("*", "").lower()
    if not body:
        raise SymmetryError(f"empty component in symmetry operator {source!r}")
    for term in re.findall(r"[+-]?[^+-]+", body):
        sign = -1.0 if term.startswith("-") else 1.0
        rest = term.lstrip("+-")
        axis = next((ax for ax in "xyz" if ax in rest), None)
        if axis is None:
            shift += sign * _ratio(rest, source)
            continue
        coefficient = rest.replace(axis, "")
        value = sign * (_ratio(coefficient, source) if coefficient else 1.0)
        # Rotation matrices are integer in any crystallographic setting; a
        # non-integer here means the string was misread, and silently rounding
        # it would hide that.
        if abs(value - round(value)) > 1e-6:
            raise SymmetryError(
                f"non-integer coefficient {value} on {axis} in operator {source!r}"
            )
        row["xyz".index(axis)] += int(round(value))
    return row, shift


def parse_xyz(text: str) -> SymOp:
    """``'-x+1/2, y, -z'`` as a SymOp."""
    source = text.strip()
    parts = [part for part in source.split(",")]
    if len(parts) != 3:
        raise SymmetryError(
            f"symmetry operator {source!r} does not have three comma-separated parts"
        )
    rows, shifts = zip(*(_component(part, source) for part in parts))
    return SymOp(
        rotation=tuple(tuple(row) for row in rows),
        translation=tuple(shift - math.floor(shift) for shift in shifts),
    )


def operators_from_cif(block) -> list[SymOp] | None:
    """The operator list of a CIF block, or None if it carries none."""
    from pysod.cif import SYMOP_TAGS

    found = block.loop_with(*SYMOP_TAGS)
    if found is None:
        # A one-operator group is sometimes written as a bare tag/value pair
        # rather than a loop.
        single = block.get(*SYMOP_TAGS)
        return [parse_xyz(single)] if single else None
    tags, rows = found
    column = block.column(tags, rows, *SYMOP_TAGS)
    operators = [parse_xyz(entry) for entry in column]
    identity = SymOp(((1, 0, 0), (0, 1, 0), (0, 0, 1)), (0.0, 0.0, 0.0))
    if identity not in operators:
        raise SymmetryError(
            "the CIF's symmetry operator list does not contain the identity "
            "'x, y, z'; it is not a complete list for its cell."
        )
    return operators


# ── the supercell expansion, as combsod performs it ──────────────────────────

@dataclass
class Expansion:
    """What ``combsod`` would make of a parent structure in a given supercell."""

    counts_unit_cell: list[int]     # atoms per species in the full unit cell
    counts_supercell: list[int]     # the same, times na*nb*nc
    merged: list[tuple[int, int]]   # (species i, species j) pairs whose images collided
    origin: list[int] = field(default_factory=list)
                                    # for each kept unit-cell image, the index of
                                    # the asymmetric-unit atom that generated it
    kept_species: list[int] = field(default_factory=list)
                                    # and its species, in the same order
    kept_coords: list[tuple[float, float, float]] = field(default_factory=list)
    kept_operator: list[int] = field(default_factory=list)
                                    # and the index, in the operator list passed
                                    # to expand(), of the operator that made it.
                                    # A displacement measured at that image is
                                    # pulled back to the asymmetric-unit atom
                                    # through this operator's rotation, which is
                                    # what lets pysod.geometry average relaxed
                                    # geometry in the parent setting.

    def supercell_origin(self, cells: int) -> list[int]:
        """Asymmetric-unit atom behind each supercell site, in ``coords`` order.

        ``build_supercell`` lays the supercell out as, for each unit-cell atom in
        turn, its ``na*nb*nc`` translates -- so supercell atom ``u*cells + t``
        comes from unit-cell image ``u``, and hence from ``origin[u]``.  This is
        what lets an EQMATRIX orbit be attributed to one parent site without any
        coordinate matching.
        """
        return [source for source in self.origin for _ in range(cells)]


def expand(coords, species, operators: list[SymOp], na: int, nb: int, nc: int) -> Expansion:
    """Atoms per species after applying *operators* and the supercell multipliers.

    A transcription of ``build_supercell`` in ``src/combsod.f90``: every operator
    is applied to every asymmetric-unit atom in order, each image is folded into
    the cell by ``cc``, and an image is kept only if it is further than ``TOL0``
    (a *squared* distance) from every image already kept.  The dedupe is over the
    whole structure at once, not per atom, so two asymmetric-unit atoms sitting
    on the same position collapse into one -- which is exactly what happens to a
    CIF that expresses A/B disorder as two atom sites at one coordinate, and is
    reported in ``merged`` so the caller can say so rather than quietly losing an
    atom.
    """
    kept: list[tuple[float, float, float]] = []
    kept_species: list[int] = []
    kept_origin: list[int] = []
    kept_operator: list[int] = []
    merged: list[tuple[int, int]] = []
    for source, (coord, sp) in enumerate(zip(coords, species)):
        for number, operator in enumerate(operators):
            image = tuple(cc(value) for value in operator.apply(coord))
            hit = None
            for index, existing in enumerate(kept):
                separation = sum((image[k] - existing[k]) ** 2 for k in range(3))
                if separation <= TOL0:
                    hit = index
                    break
            if hit is None:
                kept.append(image)
                kept_species.append(sp)
                kept_origin.append(source)
                kept_operator.append(number)
            elif kept_species[hit] != sp:
                pair = (min(kept_species[hit], sp), max(kept_species[hit], sp))
                if pair not in merged:
                    merged.append(pair)

    nspecies = max(species) + 1 if species else 0
    per_cell = [0] * nspecies
    for sp in kept_species:
        per_cell[sp] += 1
    cells = na * nb * nc
    return Expansion(
        counts_unit_cell=per_cell,
        counts_supercell=[count * cells for count in per_cell],
        merged=merged,
        origin=kept_origin,
        kept_species=kept_species,
        kept_coords=kept,
        kept_operator=kept_operator,
    )


def supercell_operators(operators: list[SymOp], na: int, nb: int,
                        nc: int) -> list[SymOp]:
    """The parent operators that survive a supercell with these multipliers.

    ``combsod`` builds the supercell group by reusing each parent rotation
    matrix *unchanged* in the supercell basis (``mgroup(op) = mgroup1(op1)`` in
    ``build_symmetry``), which is only legitimate when the matrix commutes with
    ``diag(na, nb, nc)``: an operator that maps **a** onto **b** is not a
    symmetry of a cell that has been doubled along **a** alone.  So it drops
    every operator that mixes axes with unequal multipliers, and this is a
    transcription of that rule (``op1good`` in ``src/combsod.f90``), kept
    faithful rather than principled: the ensemble's degeneracies were counted
    with exactly this group, so anything that symmetrises an average over the
    ensemble has to use the same one.  A larger group would symmetrise
    correlations the ensemble does not have.

    The images of the asymmetric unit are generated *before* this filter, with
    every operator -- which is why :func:`expand` takes the unfiltered list and
    is unaffected by this function.
    """
    if na == nb == nc:
        return list(operators)

    def mixes(rotation, pairs) -> bool:
        return any(rotation[i][j] != 0 for i, j in pairs)

    if na == nb:                      # only c is different
        forbidden = ((0, 2), (2, 0), (1, 2), (2, 1))
    elif na == nc:                    # only b
        forbidden = ((0, 1), (1, 0), (2, 1), (1, 2))
    elif nb == nc:                    # only a
        forbidden = ((1, 0), (0, 1), (2, 0), (0, 2))
    else:                             # all three different: nothing may mix
        forbidden = ((0, 1), (1, 0), (0, 2), (2, 0), (1, 2), (2, 1))
    return [operator for operator in operators
            if not mixes(operator.rotation, forbidden)]


def rotations_of(operators: list[SymOp]) -> list[tuple[tuple[int, int, int], ...]]:
    """The distinct rotation parts, in order of first appearance.

    The point group of the operator list.  Averaging a metric tensor or a
    displacement over the group is a sum over these: the translations act
    trivially on both -- a metric has no position, and a displacement is a
    difference of two of them.
    """
    out = []
    for operator in operators:
        if operator.rotation not in out:
            out.append(operator.rotation)
    return out


# ── the SGO file ─────────────────────────────────────────────────────────────

def _format_translation(value: float) -> str:
    """Short exact text for a translation, matching the style of ``sgo/*.sgo``."""
    if abs(value) < 1e-12:
        return "0"
    text = f"{value:.10f}".rstrip("0")
    return text.rstrip(".") or "0"


def format_sgo(operators: list[SymOp], title: str) -> str:
    """The SGO text for an operator list."""
    lines = [title]
    for index, operator in enumerate(operators, start=1):
        lines.append(str(index))
        for row in range(3):
            matrix = "".join(f"{operator.rotation[row][col]:4d}" for col in range(3))
            lines.append(f"{matrix}   {_format_translation(operator.translation[row])}")
    lines.append("0")
    return "\n".join(lines) + "\n"


def read_sgo(path: Path | str) -> list[SymOp]:
    """The operators of an SGO file, read as ``combsod`` reads it."""
    path = Path(path)
    tokens = path.read_text().splitlines()
    if not tokens:
        raise SymmetryError(f"{path} is empty")
    operators: list[SymOp] = []
    index = 1
    while index < len(tokens):
        header = tokens[index].split()
        index += 1
        if not header:
            continue
        if header[0] == "0":
            break
        rotation, translation = [], []
        for _ in range(3):
            if index >= len(tokens):
                raise SymmetryError(f"{path} ends in the middle of an operator")
            fields = tokens[index].split()
            index += 1
            if len(fields) < 4:
                raise SymmetryError(f"{path}: expected 'm11 m12 m13 t' but found {fields}")
            rotation.append(tuple(int(round(float(value))) for value in fields[:3]))
            translation.append(float(fields[3]))
        operators.append(SymOp(tuple(rotation), tuple(translation)))
    if not operators:
        raise SymmetryError(f"{path} contains no symmetry operators")
    return operators


# ── the sgo/ library ─────────────────────────────────────────────────────────

# Suffixes in sgo/: what each one settles, and what in a CIF would choose it.
LIBRARY_VARIANTS = {
    "_1": "origin choice 1",
    "_2": "origin choice 2",
    "_b": "unique axis b",
    "_c": "unique axis c",
    "_primitive": "rhombohedral primitive setting",
}


def library_dir(start: Path | None = None) -> Path | None:
    """The ``sgo/`` operator library: beside ``pysod``, or beside the binaries.

    One rule covers the two trees SOD builds: ``sgo/`` sits beside ``pysod/``
    in the source tree, and ``make install`` puts them beside each other again
    under ``PREFIX/lib/sod``.  A **pip-installed** ``pysod`` is the case that
    rule does not cover -- the package lands in site-packages, where no
    ``sgo/`` will ever be -- so the binaries are asked where they live and the
    library is looked for beside them.  That is the same question
    ``pysod.run.bin_dir()`` already answers, and it costs nothing when the
    first candidate is there.
    """
    here = Path(__file__).resolve().parent if start is None else Path(start).resolve()
    candidate = here.parent / "sgo"
    if candidate.is_dir():
        return candidate
    if start is not None:
        return None
    try:
        import pysod.run as sodrun

        binaries = sodrun.bin_dir()
    except Exception:
        return None
    # PREFIX/bin/sod_comb.sh alongside PREFIX/lib/sod/sgo, and the source-tree
    # layout again for a wrapper found on PATH.
    for candidate in (binaries.parent / "lib" / "sod" / "sgo", binaries.parent / "sgo"):
        if candidate.is_dir():
            return candidate
    return None


def library_candidates(number: int, directory: Path) -> list[Path]:
    """Every ``sgo/`` file that could serve space group *number*, plain one first."""
    plain = directory / f"{number:03d}.sgo"
    found = [plain] if plain.is_file() else []
    found.extend(sorted(directory.glob(f"{number:03d}_*.sgo")))
    return found


# ── does an operator set actually belong to this cell? ───────────────────────

def metric_tensor(cell) -> list[list[float]]:
    """The metric tensor G of a cell given as a, b, c, alpha, beta, gamma (degrees)."""
    a, b, c, alpha, beta, gamma = (float(value) for value in cell)
    ca, cb, cg = (math.cos(math.radians(angle)) for angle in (alpha, beta, gamma))
    return [
        [a * a, a * b * cg, a * c * cb],
        [a * b * cg, b * b, b * c * ca],
        [a * c * cb, b * c * ca, c * c],
    ]


def incompatible_operators(operators: list[SymOp], cell, tolerance: float = 1.0e-4):
    """The operators of *operators* that are not symmetries of *cell*'s lattice.

    A rotation belongs to a lattice only if it preserves distances in it, which
    in fractional coordinates is ``R^T G R = G``.  The check is worth making
    because the failure it catches is invisible in the output: an SGO for the
    wrong setting of the right space group -- unique axis c read against a
    unique-axis-b cell, a rhombohedral primitive file against a hexagonal cell --
    produces an INSOD that runs perfectly and describes a different crystal.
    """
    metric = metric_tensor(cell)
    scale = max(abs(metric[i][j]) for i in range(3) for j in range(3))
    offenders = []
    for operator in operators:
        rotation = operator.rotation
        # transformed = R^T G R
        product = [
            [sum(rotation[k][i] * metric[k][m] for k in range(3)) for m in range(3)]
            for i in range(3)
        ]
        transformed = [
            [sum(product[i][m] * rotation[m][j] for m in range(3)) for j in range(3)]
            for i in range(3)
        ]
        if any(
            abs(transformed[i][j] - metric[i][j]) > tolerance * scale
            for i in range(3) for j in range(3)
        ):
            offenders.append(operator)
    return offenders


# ── the primitive cell of a centred lattice ──────────────────────────────────

def _hnf_basis(generators: list[list[int]]) -> list[list[int]]:
    """A basis of the lattice spanned by integer row vectors, by Hermite reduction.

    Row-style HNF: eliminate downward with the Euclidean algorithm rather than
    with division, so the result stays integral and the row lattice is preserved
    at every step.  The surviving rows are a basis of the same lattice the
    generators span.
    """
    rows = [list(vector) for vector in generators]
    pivot_row = 0
    for column in range(3):
        found = next(
            (i for i in range(pivot_row, len(rows)) if rows[i][column] != 0), None
        )
        if found is None:
            continue
        rows[pivot_row], rows[found] = rows[found], rows[pivot_row]
        for i in range(pivot_row + 1, len(rows)):
            while rows[i][column] != 0:
                factor = rows[pivot_row][column] // rows[i][column]
                rows[pivot_row], rows[i] = (
                    rows[i],
                    [rows[pivot_row][k] - factor * rows[i][k] for k in range(3)],
                )
        if rows[pivot_row][column] < 0:
            rows[pivot_row] = [-value for value in rows[pivot_row]]
        pivot_row += 1
    basis = [row for row in rows[:pivot_row] if any(row)]
    if len(basis) != 3:
        raise SymmetryError(
            f"the centring vectors do not span a three-dimensional lattice "
            f"({len(basis)} independent directions)"
        )
    return basis


def _dot(u, v, metric) -> Fraction:
    return sum(u[i] * metric[i][j] * v[j] for i in range(3) for j in range(3))


def _reduce_basis(basis, metric):
    """The shortest, most symmetric basis of the same lattice, chosen canonically.

    The Hermite basis spans the right lattice but is usually a sheared cell: for
    an F-centred cubic it comes out with one edge of length *a* and two of
    *a*/sqrt2, which would put ``a != b != c`` in the INSOD of a cubic crystal.

    Two things make this fussier than it first looks.  Greedy pairwise
    shortening is order-dependent, so the same crystal reduced from two CIFs
    listing their operators in different orders gave two different cells.  And
    once the short vectors are in hand, *which* three of them to take is still a
    choice: an FCC lattice has twelve vectors of length a/sqrt2, and triples
    drawn from them can meet at 60 or at 90 degrees while spanning the same
    lattice equally well.  Only the 60-degree one is the cell everybody writes.

    So: enumerate the short lattice vectors, keep every triple that generates
    the whole lattice rather than a sublattice, and score them -- shortest total
    edge length first, then the *most symmetric metric*, then the most acute
    angles, then a fixed lexicographic order.

    Scoring on metric symmetry rather than on acuteness alone is what makes this
    right for more than one centring.  Acute angles pick out the familiar
    60-degree cell for F-centred cubic, but the conventional body-centred cubic
    rhombohedron has angles of 109.47 degrees and would lose; counting equal
    edges and equal angles instead prefers the cell that displays the crystal's
    own symmetry, which is the one everybody writes down in every system.
    """
    window = range(-3, 4)
    candidates = []
    for n1 in window:
        for n2 in window:
            for n3 in window:
                if n1 == n2 == n3 == 0:
                    continue
                vector = [
                    n1 * basis[0][k] + n2 * basis[1][k] + n3 * basis[2][k]
                    for k in range(3)
                ]
                candidates.append((_dot(vector, vector, metric), tuple(vector)))
    candidates.sort()
    # Everything up to twice the shortest edge is plenty: a Minkowski-reduced
    # basis of a centred lattice never needs a longer vector than that.
    limit = candidates[0][0] * 4
    short = [vector for length, vector in candidates if length <= limit][:60]

    target = abs(_determinant(basis))
    best = None
    for i in range(len(short)):
        for j in range(i + 1, len(short)):
            if not _rank_at_least([short[i], short[j]]):
                continue
            for k in range(j + 1, len(short)):
                trial = [list(short[i]), list(short[j]), list(short[k])]
                if abs(_determinant(trial)) != target:
                    continue
                score = (
                    sum(_dot(v, v, metric) for v in trial),   # shortest edges
                    -_symmetry_score(trial, metric),          # then most symmetric
                    -_acuteness(trial, metric),               # then most acute
                    tuple(tuple(v) for v in trial),           # then deterministic
                )
                if best is None or score < best[0]:
                    best = (score, trial)
    if best is None:
        raise SymmetryError("could not find a reduced basis for the primitive cell")
    return best[1]


def _determinant(rows) -> Fraction:
    m = rows
    return (
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    )


def _rank_at_least(rows) -> bool:
    """Are these one or two vectors linearly independent?"""
    if len(rows) == 1:
        return any(rows[0])
    a, b = rows
    cross = (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )
    return any(cross)


def _symmetry_score(basis, metric) -> int:
    """How much of the lattice's symmetry this basis puts on display.

    Counts equal pairs among the three edge lengths and among the three
    pairwise dot products.  A cell with all edges and all angles equal scores 6;
    one with three different angles scores less, even when it spans exactly the
    same lattice.  Exact rational arithmetic, so "equal" needs no tolerance.
    """
    lengths = [_dot(v, v, metric) for v in basis]
    angles = [
        _dot(basis[i], basis[j], metric)
        for i, j in ((0, 1), (0, 2), (1, 2))
    ]
    def equal_pairs(values):
        return sum(
            1 for i in range(3) for j in range(i + 1, 3) if values[i] == values[j]
        )
    return equal_pairs(lengths) + equal_pairs(angles)


def _acuteness(basis, metric) -> int:
    return sum(
        1 for i in range(3) for j in range(i + 1, 3)
        if _dot(basis[i], basis[j], metric) > 0
    )


def _nearest_int(value: Fraction) -> int:
    """Round a Fraction to the nearest integer, halves away from zero."""
    floor = value.numerator // value.denominator
    return floor if value - floor < Fraction(1, 2) else floor + 1


def centring_vectors(operators: list[SymOp]) -> list[tuple[Fraction, Fraction, Fraction]]:
    """Translations of the operators whose rotation is the identity.

    These are exactly the lattice centrings: an operator that moves every point
    by the same vector and rotates nothing is a lattice translation the
    conventional cell does not have as an edge.
    """
    identity = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    found = []
    for operator in operators:
        if operator.rotation != identity:
            continue
        vector = tuple(_as_fraction(value) for value in operator.translation)
        if any(vector) and vector not in found:
            found.append(vector)
    return found


def _as_fraction(value: float, max_denominator: int = 12) -> Fraction:
    """A translation component as the exact fraction it is meant to be.

    SGO files write 1/3 as 0.3333333333, so reading them back as floats and
    comparing for equality would fail.  Crystallographic translations have
    denominators of at most 6 (12 with the odd non-standard setting), so
    snapping to the nearest such fraction recovers the intended value exactly.
    """
    snapped = Fraction(value).limit_denominator(max_denominator)
    if abs(float(snapped) - value) > 1.0e-6:
        raise SymmetryError(
            f"translation component {value} is not a crystallographic fraction"
        )
    return snapped


def primitive_transformation(operators: list[SymOp], cell) -> list[list[Fraction]]:
    """The matrix P whose columns are the primitive basis, in conventional coordinates.

    The primitive lattice is generated by the conventional cell edges together
    with the centring vectors, so a basis of it is a lattice-basis problem:
    clear denominators, Hermite-reduce, divide back, then shorten.  Deriving it
    this way rather than from a table of centring letters means F, I, C, A, B and
    R are all handled by the same code, and a non-standard centring that a CIF
    happens to carry is handled too.
    """
    centrings = centring_vectors(operators)
    if not centrings:
        raise SymmetryError(
            "this cell is already primitive: no symmetry operator is a pure "
            "lattice translation, so there is no centring to remove."
        )
    denominator = 1
    for vector in centrings:
        for component in vector:
            denominator = denominator * component.denominator // math.gcd(
                denominator, component.denominator
            )
    generators = [[denominator if i == j else 0 for j in range(3)] for i in range(3)]
    generators += [
        [int(component * denominator) for component in vector] for vector in centrings
    ]
    metric = [[Fraction(value) for value in row] for row in _rational_metric(cell)]
    basis = _reduce_basis(_hnf_basis(generators), metric)
    # Columns of P are the primitive basis vectors in conventional coordinates.
    return [[Fraction(basis[j][i], denominator) for j in range(3)] for i in range(3)]


def _rational_metric(cell):
    """A metric tensor for basis shortening only, so approximate angles are fine."""
    return metric_tensor(cell)


def _invert(matrix):
    """Exact inverse of a 3x3 rational matrix."""
    m = [[Fraction(value) for value in row] for row in matrix]
    determinant = (
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    )
    if determinant == 0:
        raise SymmetryError("singular basis transformation")
    cofactor = [
        [
            (m[(i + 1) % 3][(j + 1) % 3] * m[(i + 2) % 3][(j + 2) % 3]
             - m[(i + 1) % 3][(j + 2) % 3] * m[(i + 2) % 3][(j + 1) % 3])
            for j in range(3)
        ]
        for i in range(3)
    ]
    # adjugate is the transpose of the cofactor matrix
    return [[cofactor[j][i] / determinant for j in range(3)] for i in range(3)]


def _matmul(a, b):
    return [
        [sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)
    ]


def cell_from_metric(metric) -> tuple[float, float, float, float, float, float]:
    """a, b, c, alpha, beta, gamma (degrees) from a metric tensor."""
    lengths = [math.sqrt(float(metric[i][i])) for i in range(3)]
    angles = []
    for i, j in ((1, 2), (0, 2), (0, 1)):
        cosine = float(metric[i][j]) / (lengths[i] * lengths[j])
        angles.append(math.degrees(math.acos(max(-1.0, min(1.0, cosine)))))
    return (*lengths, *angles)


@dataclass
class Primitive:
    """A centred cell reduced to its primitive one."""

    cell: tuple[float, float, float, float, float, float]
    operators: list[SymOp]
    transformation: list[list[Fraction]]   # P: columns are the primitive basis
    centrings: int                         # how many lattice points the conventional cell held

    def coordinate(self, fractional) -> tuple[float, float, float]:
        """A conventional fractional coordinate in the primitive basis."""
        inverse = _invert(self.transformation)
        moved = [
            sum(float(inverse[i][j]) * float(fractional[j]) for j in range(3))
            for i in range(3)
        ]
        return tuple(cc(value) for value in moved)


def to_primitive(operators: list[SymOp], cell) -> Primitive:
    """Re-express a centred conventional cell and its operators in the primitive cell.

    Everything follows from P, whose columns are the primitive basis vectors in
    conventional fractional coordinates.  A point at conventional ``x`` sits at
    ``P^-1 x``; the metric becomes ``P^T G P``; and an operator ``x -> Rx + t``
    becomes ``P^-1 R P`` with translation ``P^-1 t``.

    The operator count falls by exactly the centring multiplicity -- 192 to 48
    for an F-centred cubic -- because the centring translations, which were
    separate operators in the conventional cell, are lattice vectors here and so
    collapse onto the identity.
    """
    transformation = primitive_transformation(operators, cell)
    inverse = _invert(transformation)
    determinant = sum(
        transformation[0][i] * (
            transformation[1][(i + 1) % 3] * transformation[2][(i + 2) % 3]
            - transformation[1][(i + 2) % 3] * transformation[2][(i + 1) % 3]
        )
        for i in range(3)
    )
    centrings = int(round(1 / float(abs(determinant))))

    metric = metric_tensor(cell)
    primitive_metric = _matmul(
        _matmul([[Fraction(v) for v in row] for row in _transpose(transformation)],
                [[Fraction(v) for v in row] for row in metric]),
        transformation,
    )

    seen: dict[tuple, SymOp] = {}
    for operator in operators:
        rotation = _matmul(_matmul(inverse, [[Fraction(v) for v in row]
                                             for row in operator.rotation]),
                           transformation)
        integral = []
        for row in rotation:
            for value in row:
                if value.denominator != 1:
                    raise SymmetryError(
                        "an operator does not map the primitive lattice onto "
                        "itself; the operator list and the centring disagree"
                    )
            integral.append(tuple(int(value) for value in row))
        translation = tuple(
            sum(inverse[i][j] * _as_fraction(operator.translation[j]) for j in range(3))
            for i in range(3)
        )
        folded = tuple(value - math.floor(value) for value in translation)
        key = (tuple(integral), tuple(round(float(v), 6) for v in folded))
        if key not in seen:
            seen[key] = SymOp(
                rotation=tuple(integral),
                translation=tuple(float(value) for value in folded),
            )

    return Primitive(
        cell=cell_from_metric(primitive_metric),
        operators=list(seen.values()),
        transformation=transformation,
        centrings=centrings,
    )


def _transpose(matrix):
    return [[matrix[j][i] for j in range(3)] for i in range(3)]
