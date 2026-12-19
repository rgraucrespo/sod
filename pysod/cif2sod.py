"""A disordered CIF into a SOD project: INSOD and SGO.

Setting up a SOD project by hand means transcribing a structure into INSOD's
fixed field order, finding the right operator file in ``sgo/``, and -- the part
that actually goes wrong -- working out how many substitutions in the chosen
supercell reproduce the composition the CIF states.  That last step is
arithmetic over the number of target sites the *symmetry* generates, which is
not written anywhere in the CIF and is easy to get wrong by a factor of the
multiplicity.

This module does the transcription and that arithmetic.  Given a CIF whose
disorder is expressed the ordinary way -- two atom sites at one position with
fractional occupancies summing to one, or a single site with occupancy below one
-- and a supercell, it produces the INSOD and SGO a ``sod_comb.sh`` run needs.

Three decisions are worth stating, because they are where a generated INSOD
could differ from what a careful user would have written.

**The target is a species, not a site.**  ``sptarget`` in INSOD names a species
index, and every atom of that species is substituted.  So the disordered site
gets a species entry of its own, and if the element that remains on it also sits
on an ordered site elsewhere -- octahedral and tetrahedral iron, say -- reusing
the element symbol would silently make both sublattices targets.  In that case
the parent species is given a placeholder label (``M``, as in example03), which
never reaches an output file: ``genersod`` writes target atoms from ``newsymbol``,
so the placeholder is a bookkeeping name and nothing more.

**The composition is a rational number, not a decimal.**  A CIF writes ``0.333``
for a third, and requiring ``x * N`` to be an integer to machine precision would
reject a supercell that reproduces the composition perfectly.  The occupancy is
therefore read as the simplest fraction ``p/q`` consistent with the precision the
file was written to, and the supercell matches exactly when ``q`` divides the
number of target sites.  That also makes the failure informative: when it does
not divide, the smallest factor to scale the supercell by is ``q / gcd(q, N)``.

**Counting agrees with combsod or it is useless.**  The number of target sites
comes from ``pysod.symmetry.expand``, a transcription of ``build_supercell`` in
``src/combsod.f90`` including its tolerances, so the ``nsubs`` written here is
the count ``combsod`` will apply to the positions it finds.

The scope is deliberately one disordered sublattice with two occupants: A/B, or
A/vacancy.  Multi-target, multi-nary and molecular substitutions are all
expressible in INSOD and none of them are inferred here; a CIF carrying them is
reported rather than half-converted.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from fractions import Fraction
from pathlib import Path

from pysod import cif, insod as insod_mod, symmetry
from pysod.cif import CifError
from pysod.insod import Insod
from pysod.symmetry import SymOp, SymmetryError

ELEMENTS = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni "
    "Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I "
    "Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt "
    "Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr "
    "Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og"
).split()
_ELEMENT_SET = set(ELEMENTS)

# An occupancy this far below 1 is a rounding artefact, not a vacancy.
FULL_OCCUPANCY_SLACK = 1.0e-6


class Cif2SodError(ValueError):
    """Raised for a CIF this tool will not convert."""


@dataclass
class Site:
    """One ``_atom_site`` row, as written."""

    label: str
    element: str
    coord: tuple[float, float, float]
    occupancy: float
    occupancy_decimals: int


@dataclass
class SiteGroup:
    """Atom sites sharing one crystallographic position."""

    coord: tuple[float, float, float]
    sites: list[Site] = field(default_factory=list)

    @property
    def total_occupancy(self) -> float:
        return sum(site.occupancy for site in self.sites)

    @property
    def is_disordered(self) -> bool:
        return len(self.sites) > 1 or self.total_occupancy < 1.0 - FULL_OCCUPANCY_SLACK

    def describe(self) -> str:
        parts = ", ".join(
            f"{site.element} {site.occupancy:g}" for site in self.sites
        )
        coord = " ".join(f"{value:.4f}" for value in self.coord)
        return f"({coord}) [{parts}]"


@dataclass
class Composition:
    """What is disordered on the target sublattice."""

    substituent: str            # element symbol, or the element the vacancy replaces
    substituent_is_vacancy: bool
    remaining: str              # element symbol of what stays
    remaining_is_vacancy: bool
    x: float                    # fraction of target sites carrying the substituent
    x_exact: Fraction           # the simplest fraction consistent with the CIF's precision
    tolerance: float            # how far x could be from what the file meant

    def substituent_label(self) -> str:
        return f"%{self.substituent}" if self.substituent_is_vacancy else self.substituent

    def remaining_label(self) -> str:
        return f"%{self.remaining}" if self.remaining_is_vacancy else self.remaining


@dataclass
class Conversion:
    """The INSOD and SGO for one CIF, plus what the user should know about them."""

    insod: Insod
    sgo_text: str
    sgo_source: str
    composition: Composition
    target_sites: int
    exact: bool
    x_achieved: Fraction
    insod_nsubs: int = 0          # the target count, even when nsubs was written 0:N
    warnings: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    def write(self, directory: Path | str, force: bool = False) -> list[Path]:
        directory = Path(directory)
        directory.mkdir(parents=True, exist_ok=True)
        written = []
        for name, text in (("INSOD", insod_mod.render(self.insod)), ("SGO", self.sgo_text)):
            path = directory / name
            if path.exists() and not force:
                raise Cif2SodError(
                    f"{path} already exists. Move it aside, or pass -force to "
                    "overwrite it."
                )
            path.write_text(text)
            written.append(path)
        return written


# ── reading the structure out of the CIF ─────────────────────────────────────

def element_of(type_symbol: str | None, label: str) -> str:
    """The element an atom site names, from its type symbol or failing that its label.

    ``_atom_site_type_symbol`` is the reliable field and carries an oxidation
    state (``Fe3+``) that is stripped here.  Falling back to the label is a guess,
    so it is only accepted when the result is a real element: ``Fe2`` is iron,
    but ``Ow`` is somebody's water-oxygen naming scheme and is rejected rather
    than converted into a species SOD would carry into an input file.
    """
    for source in (type_symbol, label):
        if not source:
            continue
        stripped = re.match(r"[A-Za-z]+", source.strip())
        if not stripped:
            continue
        word = stripped.group(0)
        for length in (2, 1):
            candidate = word[:length].capitalize()
            if len(word) >= length and candidate in _ELEMENT_SET:
                if length == 2 or len(word) == 1 or not word[1].isalpha():
                    return candidate
                # A two-letter word whose first letter is an element but whose
                # pair is not: 'Ow' is not oxygen-tungsten, and not oxygen either.
                break
    raise Cif2SodError(
        f"could not tell which element atom site {label!r} is"
        + (f" (type symbol {type_symbol!r})" if type_symbol else
           "; the CIF has no _atom_site_type_symbol column")
    )


def read_sites(block: cif.CifBlock) -> list[Site]:
    """The ``_atom_site`` loop as a list of Sites, coordinates folded into the cell."""
    found = block.loop_with("_atom_site_fract_x")
    if found is None:
        raise Cif2SodError(
            "the CIF has no _atom_site loop with fractional coordinates"
        )
    tags, rows = found
    labels = block.column(tags, rows, "_atom_site_label") or [
        f"site{index}" for index in range(1, len(rows) + 1)
    ]
    types = block.column(tags, rows, "_atom_site_type_symbol")
    coords = [
        block.column(tags, rows, f"_atom_site_fract_{axis}") for axis in "xyz"
    ]
    if any(column is None for column in coords):
        raise Cif2SodError(
            "the _atom_site loop is missing one of _atom_site_fract_x/y/z"
        )
    occupancies = block.column(tags, rows, "_atom_site_occupancy")

    sites = []
    for index, label in enumerate(labels):
        raw_occupancy = occupancies[index] if occupancies else "1.0"
        if raw_occupancy in (".", "?"):
            raw_occupancy = "1.0"
        occupancy = cif.number(raw_occupancy, f"occupancy of {label}")
        if not 0.0 < occupancy <= 1.0 + FULL_OCCUPANCY_SLACK:
            raise Cif2SodError(
                f"atom site {label} has occupancy {occupancy:g}, which is not "
                "between 0 and 1"
            )
        sites.append(Site(
            label=label,
            element=element_of(types[index] if types else None, label),
            coord=tuple(
                symmetry.cc(cif.number(coords[axis][index], f"{label} coordinate"))
                for axis in range(3)
            ),
            occupancy=min(occupancy, 1.0),
            occupancy_decimals=cif.decimals(raw_occupancy),
        ))
    if not sites:
        raise Cif2SodError("the _atom_site loop is empty")
    return sites


def group_sites(sites: list[Site]) -> list[SiteGroup]:
    """Atom sites sharing a position, by combsod's own coincidence tolerance.

    Using ``TOL0`` rather than a tighter test is the point: if combsod would
    merge two positions when it builds the cell, they are one site here too, and
    a CIF that writes the A and B of a mixed site at coordinates differing in
    the fifth decimal is still one site.
    """
    groups: list[SiteGroup] = []
    for site in sites:
        for group in groups:
            separation = sum(
                (site.coord[k] - group.coord[k]) ** 2 for k in range(3)
            )
            if separation <= symmetry.TOL0:
                group.sites.append(site)
                break
        else:
            groups.append(SiteGroup(coord=site.coord, sites=[site]))
    return groups


# ── the composition ──────────────────────────────────────────────────────────

def simplest_fraction(value: float, tolerance: float, max_denominator: int = 100000) -> Fraction:
    """The fraction with the smallest denominator within *tolerance* of *value*.

    ``Fraction(0.333).limit_denominator(q)`` answers a different question -- the
    best fraction under a denominator cap -- and would return 333/1000 for a
    cap of 1000 even though 1/3 is what the file meant.  Asking for the simplest
    fraction the written precision cannot distinguish from the value is what
    turns "is this supercell commensurate?" into an exact question.
    """
    for denominator in range(1, max_denominator + 1):
        numerator = round(value * denominator)
        if abs(numerator / denominator - value) <= tolerance:
            return Fraction(numerator, denominator)
    return Fraction(value).limit_denominator(max_denominator)


def _occupancy_tolerance(sites: list[Site]) -> float:
    """How far a written occupancy could be from the number it stands for."""
    decimals = min(site.occupancy_decimals for site in sites)
    return max(0.5 * 10.0 ** (-decimals), 1.0e-9)


def read_composition(groups: list[SiteGroup], substitute: str | None) -> Composition:
    """What the disordered sublattice is made of, and which occupant substitutes.

    Every disordered group must agree: same two occupants, same fractions.
    Groups that disagree are a multi-target problem -- two sublattices with
    independent compositions, which INSOD expresses with one ``sptarget`` entry
    each -- and are reported rather than averaged into a single target that
    would let SOD move atoms between them.
    """
    disordered = [group for group in groups if group.is_disordered]
    if not disordered:
        raise Cif2SodError(
            "no partially occupied site in this CIF: every atom site has "
            "occupancy 1, so there is no substitutional disorder to enumerate."
        )

    signatures = []
    for group in disordered:
        if len(group.sites) > 2:
            raise Cif2SodError(
                f"site {group.describe()} has {len(group.sites)} occupants; only "
                "binary disorder (two occupants, or one occupant and a vacancy) "
                "is supported so far."
            )
        if group.total_occupancy > 1.0 + 1.0e-3:
            raise Cif2SodError(
                f"site {group.describe()} has occupancies summing to "
                f"{group.total_occupancy:g}, which is more than one site can "
                "hold. Either the CIF lists two distinct positions this tool "
                "has merged, or its occupancies are wrong."
            )
        if len(group.sites) == 2 and group.total_occupancy < 1.0 - 1.0e-3:
            raise Cif2SodError(
                f"site {group.describe()} has two occupants summing to "
                f"{group.total_occupancy:g}: that is A/B disorder with vacancies "
                "as well, which is a ternary target and not supported so far."
            )
        signatures.append(tuple(
            (site.element, round(site.occupancy, 6)) for site in group.sites
        ))
    if len({frozenset(signature) for signature in signatures}) > 1:
        listing = "\n".join(
            f"    {group.describe()}" for group in disordered
        )
        raise Cif2SodError(
            "the disordered sites in this CIF do not all have the same "
            "composition:\n" + listing + "\n"
            "  That is a multi-target problem -- one sptarget entry per "
            "sublattice -- and only a single target is supported so far."
        )

    sites = disordered[0].sites
    tolerance = _occupancy_tolerance(sum((group.sites for group in disordered), []))

    if len(sites) == 1:
        element = sites[0].element
        occupancy = sites[0].occupancy
        wants_element = substitute is not None and substitute.lower() not in (
            "vacancy", "vac", "%", f"%{element}".lower()
        )
        if wants_element and substitute.capitalize() != element:
            raise Cif2SodError(
                f"-substitute {substitute}: this site carries {element} and "
                f"vacancies, so the substituent can only be {element} or 'vacancy'."
            )
        # The same rule as for two occupants: the minority substitutes into the
        # majority's lattice.  On a mostly occupied site that makes the vacancies
        # the substituent; on a mostly vacant one it gives example07's
        # arrangement instead -- atoms substituted into an empty sublattice --
        # which is also what -substitute <element> asks for explicitly.
        if wants_element or (substitute is None and occupancy < 0.5):
            return Composition(
                substituent=element, substituent_is_vacancy=False,
                remaining=element, remaining_is_vacancy=True,
                x=occupancy, x_exact=simplest_fraction(occupancy, tolerance),
                tolerance=tolerance,
            )
        vacancy_fraction = 1.0 - occupancy
        return Composition(
            substituent=element, substituent_is_vacancy=True,
            remaining=element, remaining_is_vacancy=False,
            x=vacancy_fraction,
            x_exact=simplest_fraction(vacancy_fraction, tolerance),
            tolerance=tolerance,
        )

    first, second = sites
    if substitute is not None:
        wanted = substitute.capitalize()
        if wanted not in (first.element, second.element):
            raise Cif2SodError(
                f"-substitute {substitute}: this site carries "
                f"{first.element} and {second.element}."
            )
        chosen = first if wanted == first.element else second
    else:
        # The minority occupant substitutes into the majority's lattice, which
        # is how the same physical problem is written in every committed
        # example.  A tie keeps the order the CIF chose.
        chosen = second if second.occupancy < first.occupancy else first
    other = second if chosen is first else first
    return Composition(
        substituent=chosen.element, substituent_is_vacancy=False,
        remaining=other.element, remaining_is_vacancy=False,
        x=chosen.occupancy, x_exact=simplest_fraction(chosen.occupancy, tolerance),
        tolerance=tolerance,
    )


def supercell_suggestions(
    per_cell: int, supercell: tuple[int, int, int], denominator: int, limit: int = 4
) -> list[tuple[int, int, int]]:
    """Supercells that are multiples of the requested one and match exactly.

    ``N = per_cell * na * nb * nc`` has to be divisible by the composition's
    denominator, so the requested cell has to be scaled by at least
    ``q / gcd(q, N)``.  Every way of splitting that factor across the three axes
    works; the ones offered are the least anisotropic, because a supercell
    elongated along one axis is a poor model of a disordered crystal.
    """
    sites = per_cell * supercell[0] * supercell[1] * supercell[2]
    factor = denominator // math.gcd(denominator, sites)
    if factor <= 1:
        return []
    triples = set()
    for first in range(1, factor + 1):
        if factor % first:
            continue
        rest = factor // first
        for second in range(1, rest + 1):
            if rest % second:
                continue
            triples.add((first, second, rest // second))
    scaled = {
        (supercell[0] * a, supercell[1] * b, supercell[2] * c)
        for a, b, c in triples
    }
    return sorted(scaled, key=lambda cell: (max(cell) / min(cell), cell))[:limit]


# ── putting the INSOD together ───────────────────────────────────────────────

def _placeholder_label(taken: set[str]) -> str:
    """A parent-species label that is not an element already in the structure."""
    for candidate in ["M"] + [f"M{index}" for index in range(2, 10)]:
        if candidate not in taken:
            return candidate
    raise Cif2SodError("could not find a free placeholder label for the target species")


def build_species(
    groups: list[SiteGroup], composition: Composition, warnings: list[str]
) -> tuple[list[str], list[int], list[tuple[float, float, float]], int]:
    """Species symbols, atom counts and coordinates, in the CIF's own order."""
    ordered_elements = [
        group.sites[0].element for group in groups if not group.is_disordered
    ]
    target_label = composition.remaining_label()
    if target_label in ordered_elements:
        placeholder = _placeholder_label(set(ordered_elements) | {target_label})
        warnings.append(
            f"{target_label} sits on ordered sites as well as the disordered one, "
            f"so the disordered sublattice is given the placeholder species "
            f"'{placeholder}'. sptarget names a species, and reusing "
            f"'{target_label}' would make every {target_label} a substitution "
            f"target. Output files are unaffected: genersod writes target atoms "
            f"from newsymbol."
        )
        target_label = placeholder

    order: list[str] = []
    coords: dict[str, list[tuple[float, float, float]]] = {}
    for group in groups:
        key = target_label if group.is_disordered else group.sites[0].element
        if key not in coords:
            order.append(key)
            coords[key] = []
        coords[key].append(group.coord)

    flat: list[tuple[float, float, float]] = []
    for key in order:
        flat.extend(coords[key])
    return (
        order,
        [len(coords[key]) for key in order],
        flat,
        order.index(target_label) + 1,
    )


def default_title(block: cif.CifBlock, composition: Composition, source: Path) -> str:
    formula = block.get("_chemical_formula_sum", "_chemical_formula_structural")
    name = block.get("_chemical_name_mineral", "_chemical_name_systematic",
                     "_chemical_name_common")
    subject = (name or formula or block.name or source.stem).replace("\n", " ").strip()
    what = (
        f"{composition.substituent} vacancies"
        if composition.substituent_is_vacancy
        else f"{composition.substituent}/{composition.remaining} substitution"
    )
    return f"{what} in {subject} (from {source.name})"


def convert(
    cif_path: Path | str,
    supercell: tuple[int, int, int],
    *,
    block: str | None = None,
    substitute: str | None = None,
    nearest_x: bool = False,
    filer: int = -1,
    title: str | None = None,
    sgo_path: Path | str | None = None,
    primitive: bool = False,
    levels: bool = False,
) -> Conversion:
    """A disordered CIF and a supercell into the INSOD and SGO SOD would need."""
    source = Path(cif_path)
    data = cif.read(source, block)
    warnings: list[str] = []
    notes: list[str] = []

    cell_values = []
    for tag in cif.CELL_LENGTH_TAGS + cif.CELL_ANGLE_TAGS:
        written = data.get(tag)
        if written is None:
            raise Cif2SodError(f"{source} has no {tag}")
        try:
            cell_values.append(cif.number(written, tag))
        except CifError as exc:
            raise Cif2SodError(f"{source}: {exc}") from None
    cell = tuple(cell_values)

    operators, sgo_source, sgo_text = resolve_operators(
        data, source, sgo_path, cell, notes
    )
    offenders = symmetry.incompatible_operators(operators, cell)
    if offenders:
        example = offenders[0]
        raise Cif2SodError(
            f"{len(offenders)} of the {len(operators)} symmetry operators "
            f"({sgo_source}) are not symmetries of this cell's lattice -- the "
            f"first has rotation {example.rotation}. The operators and the cell "
            f"parameters describe different crystals, which would give an INSOD "
            f"that runs and enumerates the wrong structure."
        )

    sites = read_sites(data)
    groups = group_sites(sites)
    composition = read_composition(groups, substitute)
    symbols, natsp0, coords, target_index = build_species(groups, composition, warnings)

    if primitive:
        cell, operators, coords, sgo_text, sgo_source = _reduce_to_primitive(
            operators, cell, coords, sgo_source, notes
        )

    species_of_atom = [
        index for index, count in enumerate(natsp0) for _ in range(count)
    ]
    expansion = symmetry.expand(coords, species_of_atom, operators, *supercell)
    if expansion.merged:
        collided = ", ".join(
            f"{symbols[a]} and {symbols[b]}" for a, b in expansion.merged
        )
        raise Cif2SodError(
            f"applying the symmetry operators puts different species on the same "
            f"position ({collided}). Either the CIF's operator list does not "
            f"belong to its coordinates, or two sites that share a position were "
            f"not recognised as one disordered site."
        )
    target_sites = expansion.counts_supercell[target_index - 1]
    if target_sites == 0:
        raise Cif2SodError("the target species has no sites in this supercell")

    nsubs, exact = substitution_count(composition, target_sites)
    achieved = Fraction(nsubs, target_sites)
    if not exact:
        message = compose_mismatch_message(
            composition, achieved, target_sites,
            expansion.counts_unit_cell[target_index - 1], supercell
        )
        if not nearest_x:
            raise Cif2SodError(message + "\n  Pass -nearestx to accept the nearest "
                               "composition this supercell can express.")
        warnings.append(message)
    if nsubs == 0 and composition.x_exact > 0:
        warnings.append(
            f"the nearest count is 0 substitutions: {target_sites} target sites "
            f"cannot express x = {composition.x_exact}, so the INSOD describes the "
            "unsubstituted parent. A larger supercell is needed for this composition."
        )

    built = Insod(
        title=title or default_title(data, composition, source),
        cell=cell,
        symbols=symbols,
        natsp0=natsp0,
        coords=coords,
        supercell=tuple(supercell),
        sptarget=[target_index],
        nsubs=[[f"0:{nsubs}"]] if levels else [[nsubs]],
        newsymbols=[[composition.substituent_label(), composition.remaining_label()]],
        filer=filer,
        provenance=[
            f"Written by sod_cif2sod.sh from {source.name}",
            f"Symmetry operators: {sgo_source}",
            f"Target composition x = {composition.x_exact} "
            f"({float(composition.x_exact):.6g}); "
            f"{nsubs} of {target_sites} sites -> x = {achieved} "
            f"({float(achieved):.6g})",
        ],
    )
    built.validate()

    return Conversion(
        insod=built,
        sgo_text=sgo_text,
        sgo_source=sgo_source,
        composition=composition,
        target_sites=target_sites,
        exact=exact,
        x_achieved=achieved,
        insod_nsubs=nsubs,
        warnings=warnings,
        notes=notes,
    )


def substitution_count(composition: Composition, target_sites: int) -> tuple[int, bool]:
    """How many substitutions reproduce the composition, and whether they do so exactly."""
    fraction = composition.x_exact
    if target_sites % fraction.denominator == 0:
        return fraction.numerator * (target_sites // fraction.denominator), True
    return round(float(fraction) * target_sites), False


def compose_mismatch_message(
    composition: Composition,
    achieved: Fraction,
    target_sites: int,
    per_cell: int,
    supercell: tuple[int, int, int],
) -> str:
    """Why this supercell does not fit the composition, and what would."""
    wanted = composition.x_exact
    lines = [
        f"the {supercell[0]}x{supercell[1]}x{supercell[2]} supercell has "
        f"{plural(target_sites, 'target site')}, which cannot express "
        f"x = {wanted} ({float(wanted):.6g}): that needs a multiple of "
        f"{wanted.denominator} sites. The nearest is "
        f"{achieved.numerator}/{target_sites} = x {float(achieved):.6g}, off by "
        f"{abs(float(achieved) - float(wanted)):.4g}."
    ]
    suggestions = supercell_suggestions(per_cell, supercell, wanted.denominator)
    if suggestions:
        listing = "; ".join(
            f"{a}x{b}x{c} ({per_cell * a * b * c} sites, "
            + plural(
                wanted.numerator * per_cell * a * b * c // wanted.denominator,
                "substitution",
            )
            + ")"
            for a, b, c in suggestions
        )
        lines.append(f"  Supercells that do match exactly: {listing}.")
    return "\n".join(lines)


def plural(count: int, noun: str) -> str:
    return f"{count} {noun}" if count == 1 else f"{count} {noun}s"


def resolve_operators(
    data: cif.CifBlock,
    source: Path,
    sgo_path: Path | str | None,
    cell: tuple[float, ...],
    notes: list[str],
) -> tuple[list[SymOp], str, str]:
    """The operators to use, where they came from, and the SGO text to write.

    An explicit ``-sgo`` file wins.  Failing that the CIF's own operator list is
    used, which is the case that needs no guessing: it is stated in the same
    setting as the coordinates beside it.  Only a CIF with no operator list at
    all falls back to the ``sgo/`` library, and then only when the space-group
    number it gives has exactly one file there -- origin choice, unique axis and
    the rhombohedral setting are not recoverable from a number, and picking one
    at random would produce a plausible INSOD describing a different crystal.
    """
    if sgo_path is not None:
        path = Path(sgo_path)
        operators = symmetry.read_sgo(path)
        return operators, f"{path} (given with -sgo)", path.read_text()

    try:
        operators = symmetry.operators_from_cif(data)
    except SymmetryError as exc:
        raise Cif2SodError(f"{source}: {exc}") from None
    if operators:
        number = data.get(*cif.SPACEGROUP_NUMBER_TAGS)
        name = data.get(*cif.SPACEGROUP_NAME_TAGS)
        described = " ".join(
            part for part in (
                f"space group {number}" if number else "",
                f"({name})" if name else "",
            ) if part
        ) or "space group not named"
        title = f"{described}, {len(operators)} operators, from {source.name}"
        return operators, f"{len(operators)} from the CIF's own list", \
            symmetry.format_sgo(operators, title)

    number_text = data.get(*cif.SPACEGROUP_NUMBER_TAGS)
    if not number_text:
        raise Cif2SodError(
            f"{source} gives neither a symmetry operator list "
            f"(_space_group_symop_operation_xyz) nor a space group number, so "
            f"the SGO file cannot be derived. Pass -sgo with an operator file, "
            f"or re-export the CIF with its symmetry."
        )
    number = int(cif.number(number_text, "space group number"))
    directory = symmetry.library_dir()
    if directory is None:
        raise Cif2SodError("could not find the sgo/ operator library beside pysod")
    candidates = symmetry.library_candidates(number, directory)
    if not candidates:
        raise Cif2SodError(
            f"space group {number} is not in the sgo/ library; build the operator "
            f"file by hand and pass it with -sgo (see README.md, 'The SGO file')"
        )
    chosen = _choose_library_file(candidates, number, cell, source)
    alternatives = [path.name for path in candidates if path != chosen]
    notes.append(
        f"the CIF carries no operator list; using {chosen.name} from the sgo/ "
        f"library for space group {number}."
        + (f" The library also has {', '.join(alternatives)} for other settings "
           f"of this group -- check that the coordinates were written in the one "
           f"used here, and pass -sgo if not." if alternatives else "")
    )
    return symmetry.read_sgo(chosen), f"sgo/{chosen.name}", chosen.read_text()


def _choose_library_file(
    candidates: list[Path], number: int, cell: tuple[float, ...], source: Path
) -> Path:
    """Which ``sgo/`` file to use for a space-group number with several settings.

    Settings that are not symmetries of the cell's own lattice are ruled out
    first -- that is what distinguishes unique axis b from unique axis c, and a
    rhombohedral primitive file from a hexagonal one, without guessing.  Among
    what is left, ``NNN.sgo`` is the library's conventional setting and is taken
    when it exists.  An origin choice is *not* settled by the lattice, so a
    number whose surviving candidates differ only in origin is refused rather
    than guessed: both would produce a plausible INSOD, and one of them would
    describe a different crystal.
    """
    fits = [
        path for path in candidates
        if not symmetry.incompatible_operators(symmetry.read_sgo(path), cell)
    ]
    if not fits:
        listing = ", ".join(path.name for path in candidates)
        raise Cif2SodError(
            f"{source}: none of the sgo/ settings for space group {number} "
            f"({listing}) are symmetries of this cell's lattice. Either the cell "
            f"parameters and the space group number disagree, or the structure is "
            f"in a setting the library does not carry; pass -sgo with the right "
            f"operator file."
        )
    plain = next((path for path in fits if "_" not in path.stem), None)
    if plain is not None:
        return plain
    if len(fits) == 1:
        return fits[0]
    listing = ", ".join(path.name for path in fits)
    raise Cif2SodError(
        f"{source} has no symmetry operator list, and space group {number} "
        f"has more than one setting in the sgo/ library that fits this cell: "
        f"{listing}.\n"
        f"  A space group number does not fix the origin choice, and the wrong "
        f"one gives a wrong structure. Pass -sgo with the right file, or "
        f"re-export the CIF with its _space_group_symop_operation_xyz loop."
    )


def _reduce_to_primitive(operators, cell, coords, sgo_source, notes):
    """Re-express the structure in the primitive cell of its centred lattice.

    Worth doing whenever the supercell is the thing being chosen.  A 3x3x3
    supercell of an F-centred conventional cell is 4 times larger than a 3x3x3
    supercell of the primitive cell, and the enumeration cost is combinatorial in
    that size -- so the primitive cell is very often the one a study actually
    wants, and the CIF is very often written in the conventional one.
    """
    try:
        reduced = symmetry.to_primitive(operators, cell)
    except SymmetryError as exc:
        raise Cif2SodError(f"-primitive: {exc}") from None

    moved = [reduced.coordinate(coord) for coord in coords]
    notes.append(
        f"reduced to the primitive cell: {reduced.centrings} lattice points per "
        f"conventional cell, so {len(operators)} operators become "
        f"{len(reduced.operators)} and the cell becomes "
        f"{reduced.cell[0]:.4f} {reduced.cell[1]:.4f} {reduced.cell[2]:.4f} "
        f"{reduced.cell[3]:.2f} {reduced.cell[4]:.2f} {reduced.cell[5]:.2f}. "
        f"The supercell multipliers now apply to this cell."
    )
    title = (
        f"primitive cell derived from {sgo_source}, "
        f"{len(reduced.operators)} operators"
    )
    return (
        reduced.cell,
        reduced.operators,
        moved,
        symmetry.format_sgo(reduced.operators, title),
        f"{len(reduced.operators)} in the primitive cell, from {sgo_source}",
    )
