"""VASP output that SOD's per-atom tools consume.

Currently the NMR chemical shielding written by a ``LCHIMAG = .TRUE.``
calculation, turned into the ``cYY/ATOMDATA`` that ``sod_mace_trainlocal.sh``
learns from.

The arithmetic is trivial -- a shielding is a number in the OUTCAR and a shift
is ``sigma_ref - sigma`` -- and the whole difficulty is atom order.

``ATOMDATA`` indices refer to the atom order of the *structure file* SOD wrote,
and VASP's POSCAR is not in that order: ``sw_write_poscar`` in
``src/structwriters.f90`` regroups atoms by species, because POSCAR's format
demands one count per element, while ``sw_write_cif_p1`` emits the raw order
``genersod`` built.  So ion 1 in the OUTCAR is very often not atom 1 in the CIF,
and attaching shifts by ion number would put every value on the wrong atom --
silently, since the resulting spectrum looks entirely plausible.

The mapping is therefore derived and then *verified against positions*, not
assumed: each VASP ion is matched to the structure atom sharing its fractional
coordinates, under the minimum-image convention, and a match that is not unique
is an error rather than a guess.  Checking elements alone would not do, because
the dangerous permutation -- Li atoms reordered among themselves -- passes an
element check and ruins the labels.

Stdlib only, like the rest of the per-atom chain: reading a text file and
writing a text file should not need numpy, ASE or a machine-learning stack.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

# Matching a VASP ion to a structure atom. Both files describe the same
# configuration before relaxation, so agreement should be exact to the precision
# each was written with (POSCAR F12.8, SOD's CIF F9.7); this is slack enough for
# that and far tighter than any interatomic distance.
POSITION_TOLERANCE = 1.0e-4

CSA_HEADER = "CSA tensor"
_SUMMARY = re.compile(
    r"^\s*\(\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s*\)"
    r"\s*\(\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s*\)\s*$"
)

# VASP 6.4.3 and earlier lay the CSA block out differently, and -- the part that
# matters -- with the opposite sign. They write two plain tables, headed
# "(absolute, valence only)" and "(absolute, valence and core)", whose columns
# are ATOM ISO_SHIFT SPAN SKEW twice over, excluding then including G=0. From
# 6.6 the block became per-ion BDIR rows closed by a parenthesised summary and
# the printed isotropic value became the shielding itself; LNMRLEG = .TRUE.
# restores the old layout.
#
#     sigma(6.4.3) = -ISO_SHIFT        sigma(6.6) = iso_shield
#
# Checked on one LiCl cell computed both ways, on two nuclei an order of
# magnitude apart: Li gives +91.4417 (6.6.1) against -91.4496 (6.4.3) and Cl
# +925.6654 against -925.6735, agreeing to 7.9 and 8.1 ppb. The sign relation
# is therefore global, not a property of one element.
_LEGACY_CORE_TABLE = "(absolute, valence and core)"
_LEGACY_VALENCE_TABLE = "(absolute, valence only)"
_LEGACY_ROW = re.compile(r"^\s*(\d+)" + r"\s+([-\d.]+)" * 6 + r"\s*$")


class VaspError(ValueError):
    """Raised for VASP output this reader cannot make sense of."""


@dataclass(frozen=True)
class Shielding:
    """One ion's isotropic shielding and lineshape parameters, in ppm."""

    isotropic: float           # including the G=0 contribution
    span: float
    skew: float
    isotropic_no_g0: float     # excluding it

    def value(self, include_g0: bool = True) -> float:
        return self.isotropic if include_g0 else self.isotropic_no_g0


def read_shieldings(outcar: Path | str) -> list[Shielding]:
    """Isotropic shieldings, one per ion, in VASP's own ion order.

    Read from the CSA tensor block, which is the one that already includes the
    isotropic core contribution -- for a PAW without the relevant core states in
    valence that term is large (1051 ppm for Cl with a frozen 2p core), and
    taking the bare orbital contribution instead would be wrong by exactly it.

    Each ion contributes one parenthesised summary line holding
    ``(iso span skew)`` excluding the G=0 term and then ``(iso span skew)``
    including it.  Both are kept; the caller says which it wants, and must use
    the same choice for the reference compound.

    Two output layouts are understood.  VASP 6.6 and later write the per-ion
    summary described above.  VASP 6.4.3 and earlier write two plain tables and
    print the *negative* of the shielding, which this reader flips so that both
    versions return the same quantity; see the comment on ``_LEGACY_ROW``.  The
    isotropic value is the part validated across versions -- ``span`` and
    ``skew`` are returned as printed and have not been cross-checked between
    the two layouts, so treat them as layout-dependent until they are.
    """
    path = Path(outcar)
    try:
        text = path.read_text(errors="replace")
    except OSError as exc:
        raise VaspError(f"could not read {path}: {exc}") from exc

    start = text.find(CSA_HEADER)
    if start < 0:
        raise VaspError(
            f"{path} has no '{CSA_HEADER}' block. The calculation needs "
            "LCHIMAG = .TRUE. and must have run to completion."
        )
    block = text[start:]

    found = _read_modern_block(block)
    if not found:
        found = _read_legacy_block(block, path)
    if not found:
        raise VaspError(
            f"{path}: the '{CSA_HEADER}' block holds no per-ion summary lines. "
            "The run may have stopped part way through the linear response."
        )
    return found


def _read_modern_block(block: str) -> list[Shielding]:
    """VASP 6.6 layout: one parenthesised summary line per ion."""
    found = []
    for line in block.splitlines():
        match = _SUMMARY.match(line)
        if match:
            no_g0 = [float(value) for value in match.group(1, 2, 3)]
            with_g0 = [float(value) for value in match.group(4, 5, 6)]
            found.append(Shielding(
                isotropic=with_g0[0], span=with_g0[1], skew=with_g0[2],
                isotropic_no_g0=no_g0[0],
            ))
    return found


def _read_legacy_block(block: str, path: Path) -> list[Shielding]:
    """VASP 6.4.3 layout: the valence-and-core table, with the sign flipped."""
    marker = block.find(_LEGACY_CORE_TABLE)
    if marker < 0:
        if _LEGACY_VALENCE_TABLE in block:
            raise VaspError(
                f"{path}: the '{CSA_HEADER}' block has only the "
                f"'{_LEGACY_VALENCE_TABLE}' table, with no "
                f"'{_LEGACY_CORE_TABLE}'. That table omits the isotropic core "
                "contribution, and subtracting it from a reference that "
                "includes the core is wrong by exactly that term -- 97.7 ppm "
                "for Li with a frozen 1s core. Rerun with ICHIBARE = 1."
            )
        return []

    found = []
    for line in block[marker:].splitlines()[1:]:
        match = _LEGACY_ROW.match(line)
        if match is None:
            if found:
                break               # past the end of the table
            continue
        values = [float(value) for value in match.group(2, 3, 4, 5, 6, 7)]
        found.append(Shielding(
            isotropic=-values[3], span=values[4], skew=values[5],
            isotropic_no_g0=-values[0],
        ))
    return found


@dataclass
class Cell:
    """A structure, as either a POSCAR or a SOD CIF gives it."""

    symbols: list[str]
    positions: list[tuple[float, float, float]]   # fractional

    def __len__(self) -> int:
        return len(self.symbols)


def read_poscar(path: Path | str) -> Cell:
    """Species and fractional coordinates from a POSCAR or CONTCAR."""
    path = Path(path)
    lines = path.read_text(errors="replace").splitlines()
    if len(lines) < 8:
        raise VaspError(f"{path} is too short to be a POSCAR")
    try:
        names = lines[5].split()
        if not names or names[0][:1].isdigit():
            raise VaspError(
                f"{path} has no species-name line. This reader needs the VASP 5 "
                "format, where line 6 names the elements."
            )
        counts = [int(value) for value in lines[6].split()]
    except ValueError as exc:
        raise VaspError(f"{path}: could not read the species counts: {exc}") from None
    if len(names) != len(counts):
        raise VaspError(
            f"{path}: {len(names)} species names but {len(counts)} counts"
        )

    index = 7
    mode = lines[index].strip().lower()
    if mode.startswith("s"):          # selective dynamics
        index += 1
        mode = lines[index].strip().lower()
    if not mode.startswith("d"):
        raise VaspError(
            f"{path}: coordinates are '{lines[index].strip()}'; this reader "
            "needs Direct (fractional) coordinates."
        )
    index += 1

    symbols, positions = [], []
    for name, count in zip(names, counts):
        for _ in range(count):
            if index >= len(lines):
                raise VaspError(f"{path}: ran out of coordinate lines")
            fields = lines[index].split()
            index += 1
            if len(fields) < 3:
                raise VaspError(f"{path}: malformed coordinate line: {fields}")
            symbols.append(name)
            positions.append(tuple(float(value) for value in fields[:3]))
    return Cell(symbols=symbols, positions=positions)


def read_sod_cif(path: Path | str) -> Cell:
    """Species and fractional coordinates from the P1 CIF SOD writes."""
    from pysod import cif

    block = cif.read(path)
    found = block.loop_with("_atom_site_fract_x")
    if found is None:
        raise VaspError(f"{path} has no _atom_site loop")
    tags, rows = found
    labels = block.column(tags, rows, "_atom_site_label") or []
    types = block.column(tags, rows, "_atom_site_type_symbol")
    if types is None:
        types = [re.match(r"[A-Za-z]+", label).group(0) for label in labels]
    coords = [block.column(tags, rows, f"_atom_site_fract_{axis}") for axis in "xyz"]
    if any(column is None for column in coords):
        raise VaspError(f"{path}: the _atom_site loop has no fractional coordinates")
    return Cell(
        symbols=[re.match(r"[A-Za-z]+", value).group(0) for value in types],
        positions=[
            tuple(cif.number(coords[axis][i], "coordinate") for axis in range(3))
            for i in range(len(rows))
        ],
    )


def _separation(a, b) -> float:
    """Fractional distance under the minimum-image convention."""
    total = 0.0
    for i in range(3):
        delta = a[i] - b[i]
        delta -= round(delta)
        total += delta * delta
    return total ** 0.5


def ion_to_atom(vasp: Cell, structure: Cell) -> list[int]:
    """Map each VASP ion to its index in the structure's atom order.

    Returned as 0-based structure indices, one per VASP ion in ion order.

    Matched on position rather than on the species-grouping rule that produced
    the POSCAR, so the result is verified rather than assumed.  That matters
    because the failure this prevents -- atoms of one element permuted among
    themselves -- survives any check based on element identity, and would attach
    every shift to the wrong atom while leaving a spectrum that looks right.
    """
    if len(vasp) != len(structure):
        raise VaspError(
            f"the VASP cell has {len(vasp)} ions but the structure has "
            f"{len(structure)} atoms; they are not the same configuration."
        )
    mapping = []
    used = set()
    for ion, (symbol, position) in enumerate(zip(vasp.symbols, vasp.positions), start=1):
        matches = [
            index for index, candidate in enumerate(structure.positions)
            if index not in used and _separation(position, candidate) <= POSITION_TOLERANCE
        ]
        if not matches:
            raise VaspError(
                f"VASP ion {ion} ({symbol}) at "
                f"{tuple(round(v, 5) for v in position)} matches no atom of the "
                f"structure. The OUTCAR and the structure file describe different "
                f"configurations, or the POSCAR was written after a relaxation "
                f"moved the atoms -- match against the input POSCAR, not CONTCAR."
            )
        if len(matches) > 1:
            raise VaspError(
                f"VASP ion {ion} ({symbol}) matches {len(matches)} structure "
                f"atoms within {POSITION_TOLERANCE}; the atom order cannot be "
                f"resolved, so no labels are written."
            )
        index = matches[0]
        if structure.symbols[index] != symbol:
            raise VaspError(
                f"VASP ion {ion} is {symbol} but the structure atom at that "
                f"position is {structure.symbols[index]}."
            )
        used.add(index)
        mapping.append(index)
    return mapping


def shifts(
    outcar: Path | str,
    poscar: Path | str,
    structure: Path | str,
    *,
    element: str,
    reference: float,
    include_g0: bool = True,
) -> dict[int, float]:
    """``{1-based structure atom index: chemical shift in ppm}`` for one element.

    ``delta = reference - sigma``, the usual convention, with ``reference`` the
    isotropic shielding of the standard computed the same way.  Restricted to one
    element because that is what a per-nucleus spectrum is about, and because
    mixing elements in one ATOMDATA would give ``trainlocal`` a target with two
    unrelated scales in it.
    """
    shieldings = read_shieldings(outcar)
    vasp = read_poscar(poscar)
    if len(shieldings) != len(vasp):
        raise VaspError(
            f"{outcar} reports {len(shieldings)} shieldings but {poscar} has "
            f"{len(vasp)} ions."
        )
    target = read_sod_cif(structure) if str(structure).endswith(".cif") \
        else read_poscar(structure)
    mapping = ion_to_atom(vasp, target)

    wanted = element.capitalize()
    if wanted not in target.symbols:
        raise VaspError(
            f"{structure} holds no {wanted}; it has "
            f"{', '.join(sorted(set(target.symbols)))}."
        )
    return {
        mapping[ion] + 1: reference - shieldings[ion].value(include_g0)
        for ion in range(len(vasp))
        if vasp.symbols[ion] == wanted
    }


def format_atomdata(values: dict[int, float], header: list[str]) -> str:
    """The two-column ATOMDATA text, sorted by atom index."""
    lines = [f"# {line}" for line in header]
    lines += [f"{index}  {values[index]:.6f}" for index in sorted(values)]
    return "\n".join(lines) + "\n"
