"""Writing a CIF, with the disorder put back in.

The counterpart to ``pysod.cif``, which reads one.  The two exist for the same
reason: a general structure library resolves a CIF to a definite set of atoms,
and what SOD produces at the end of an ensemble average is the opposite -- one
crystallographic site carrying several species with fractional occupancies, in
the symmetry of the parent rather than in P1.

Stdlib only, like the reader.  What it writes is the subset of CIF 1.1 that a
refinement program, VESTA, or ``pysod.cif`` itself will read back: cell, space
group, the symmetry operator loop, and an atom-site loop with occupancies.

Occupancies are written with enough digits to be normalisable (``%.6f``); a
thermal average is a real number and rounding it to two decimals in the file
throws away the answer.  ``_atom_site_occupancy`` below 1 is what makes the
site disordered, and several rows sharing one coordinate is how CIF expresses
a mixed site -- see the ``_atom_site_label`` convention in the writer.

Displacement parameters are optional and are written only when the caller has
them, as ``_atom_site_U_iso_or_equiv`` plus an ``_atom_site_aniso_U_ij`` loop
for the sites whose symmetry allows anisotropy.  In SOD's case they hold
*static* disorder rather than vibration, which no CIF tag can say, so the
header comment does.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction
from pathlib import Path

AXES = ("x", "y", "z")

Matrix = list[list[float]]


@dataclass
class Site:
    """One row of the atom-site loop.

    ``u_iso`` and ``u_aniso`` are the displacement parameters, in angstrom^2.
    They are optional, and when they are there they carry a spread that is
    *static* rather than thermal -- the width of the distribution of positions
    the ensemble's configurations put this atom in.  A refinement absorbs
    exactly that into its ADPs, which is why the file uses the standard tags;
    the accompanying comment says what they are, since nothing in the tag
    itself distinguishes static disorder from vibration.
    """

    label: str
    symbol: str
    x: float
    y: float
    z: float
    occupancy: float = 1.0
    u_iso: float | None = None
    u_aniso: Matrix | None = None            # U^ij, CIF's reciprocal-axis form


def format_translation(value: float, max_denominator: int = 24) -> str:
    """A translation as the exact fraction a CIF operator string wants."""
    fraction = Fraction(value).limit_denominator(max_denominator)
    if fraction == 0:
        return ""
    if fraction.denominator == 1:
        return f"{fraction.numerator:+d}"
    return f"{fraction.numerator:+d}/{fraction.denominator}"


def format_xyz(operator) -> str:
    """A :class:`pysod.symmetry.SymOp` as ``x, y, z`` notation.

    The inverse of ``symmetry.parse_xyz``, and the form
    ``_space_group_symop_operation_xyz`` takes.
    """
    parts = []
    for row in range(3):
        term = ""
        for column in range(3):
            coefficient = operator.rotation[row][column]
            if coefficient == 0:
                continue
            axis = AXES[column]
            if coefficient == 1:
                term += f"+{axis}"
            elif coefficient == -1:
                term += f"-{axis}"
            else:
                term += f"{coefficient:+d}{axis}"
        term += format_translation(operator.translation[row])
        term = term.lstrip("+") or "0"
        parts.append(term)
    return ", ".join(parts)


@dataclass
class Structure:
    """Everything the writer needs."""

    cell: tuple[float, float, float, float, float, float]
    sites: list[Site]
    operators: list = field(default_factory=list)       # symmetry.SymOp
    name: str = "average"
    spacegroup_name: str | None = None
    spacegroup_number: int | None = None
    comments: list[str] = field(default_factory=list)
    extra: list[tuple[str, str]] = field(default_factory=list)


def _quote(text: str) -> str:
    if not text:
        return "''"
    if any(character in text for character in " \t'\""):
        if "'" not in text:
            return f"'{text}'"
        return f'"{text}"'
    return text


def render(structure: Structure) -> str:
    """The CIF text."""
    out: list[str] = []
    for comment in structure.comments:
        out.append(f"# {comment}" if comment else "#")
    if structure.comments:
        out.append("")

    out.append(f"data_{structure.name}")
    out.append("")
    labels = ("_cell_length_a", "_cell_length_b", "_cell_length_c",
              "_cell_angle_alpha", "_cell_angle_beta", "_cell_angle_gamma")
    for tag, value in zip(labels, structure.cell):
        out.append(f"{tag:<24}{value:12.6f}")
    out.append("")

    if structure.spacegroup_name:
        out.append(f"{'_space_group_name_H-M_alt':<24} {_quote(structure.spacegroup_name)}")
    if structure.spacegroup_number is not None:
        out.append(f"{'_space_group_IT_number':<24} {structure.spacegroup_number}")
    if structure.spacegroup_name or structure.spacegroup_number is not None:
        out.append("")

    for tag, value in structure.extra:
        out.append(f"{tag:<40} {_quote(value)}")
    if structure.extra:
        out.append("")

    if structure.operators:
        out.append("loop_")
        out.append("_space_group_symop_operation_xyz")
        for operator in structure.operators:
            out.append(f"  '{format_xyz(operator)}'")
        out.append("")

    isotropic = [site for site in structure.sites if site.u_iso is not None]
    out.append("loop_")
    out.append("_atom_site_label")
    out.append("_atom_site_type_symbol")
    out.append("_atom_site_fract_x")
    out.append("_atom_site_fract_y")
    out.append("_atom_site_fract_z")
    out.append("_atom_site_occupancy")
    if isotropic:
        # One loop, so every row needs the column: a site with no spread of its
        # own -- an atom that never moved in any configuration -- gets 0 rather
        # than a '?', because 0 is what the calculation found.
        out.append("_atom_site_U_iso_or_equiv")
        out.append("_atom_site_adp_type")
    for site in structure.sites:
        row = (f"  {site.label:<8} {site.symbol:<4} "
               f"{site.x:11.6f} {site.y:11.6f} {site.z:11.6f} "
               f"{site.occupancy:10.6f}")
        if isotropic:
            row += (f" {site.u_iso or 0.0:10.6f} "
                    f"{'Uani' if site.u_aniso is not None else 'Uiso':<5}")
        out.append(row)

    anisotropic = [site for site in structure.sites if site.u_aniso is not None]
    if anisotropic:
        out.append("")
        out.append("loop_")
        out.append("_atom_site_aniso_label")
        for i, j in ((1, 1), (2, 2), (3, 3), (1, 2), (1, 3), (2, 3)):
            out.append(f"_atom_site_aniso_U_{i}{j}")
        for site in anisotropic:
            u = site.u_aniso
            values = (u[0][0], u[1][1], u[2][2], u[0][1], u[0][2], u[1][2])
            out.append(f"  {site.label:<8} "
                       + " ".join(f"{value:11.6f}" for value in values))
    return "\n".join(out) + "\n"


def write(path: Path | str, structure: Structure) -> None:
    Path(path).write_text(render(structure))
