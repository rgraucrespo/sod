"""The INSOD file: the parent structure and what is disordered on it.

INSOD is SOD's primary input, read by ``read_insod`` in ``src/insod_reader.f90``
and therefore by ``combsod``, ``genersod``, ``randomsod`` and the rest.  Its
reader skips blank lines and lines beginning with ``#``, so the comments that
make the committed examples readable are genuinely comments; what it consumes is
the sequence of data lines, and that sequence is fixed:

    title
    a b c alpha beta gamma
    nsp
    symbol(1:nsp)
    natsp0(1:nsp)
    coords0            -- one x y z line per atom, sum(natsp0) of them
    na nb nc
    sptarget           -- one species index per target site
    nsubs              -- one line per target site
    newsymbol          -- one line per target site, k+1 symbols
    FILER

This module writes that file, with the same comment block the examples carry, so
a generated INSOD and a hand-written one are the same kind of object and can be
edited the same way.  It also reads one back: ``read`` follows the same data-line
rule as ``next_data_line`` in the Fortran reader -- strip the line, skip it if it
is empty or begins with ``#``, and consume what is left in the fixed order above.
The Fortran reader remains the definition of the format; this is a transcription
of it, and a disagreement between the two is a bug here.

Field widths are the Fortran ones, and they bite: ``symbol`` is ``character(len=3)``
and ``newsymbol`` is ``character(len=5)`` (a prefix plus four characters), so a
longer label is silently truncated on read -- or, for an ``@NAME`` molecule,
surfaces much later as a missing ``NAME.xyz``.  ``validate`` refuses them here
instead.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

SYMBOL_WIDTH = 3        # character(len=3) :: symbol
NEWSYMBOL_WIDTH = 5     # character(len=5) :: newsymbol
NTARGET_MAX = 5         # insod_ntargetmax
NK_MAX = 5              # insod_nkmax
NSPECIES_MAX = 10       # nspmax in combsod.f90

FILER_CHOICES = {
    -1: "none (enumeration only)",
    0: "CIF",
    1: "GULP",
    2: "LAMMPS",
    11: "VASP",
    12: "CASTEP",
    13: "QE",
}


class InsodError(ValueError):
    """Raised for an INSOD that the Fortran reader would reject or misread."""


@dataclass
class Insod:
    """Everything an INSOD file states."""

    title: str
    cell: tuple[float, float, float, float, float, float]
    symbols: list[str]
    natsp0: list[int]
    coords: list[tuple[float, float, float]]
    supercell: tuple[int, int, int]
    sptarget: list[int]                 # 1-based species indices
    nsubs: list[list]                  # one list per target site; an entry
                                       # may be the string "X:Y" for a range
    newsymbols: list[list[str]]         # one list per target site, k+1 entries
    filer: int = -1
    provenance: list[str] = field(default_factory=list)

    def validate(self) -> None:
        if len(self.symbols) != len(self.natsp0):
            raise InsodError(
                f"{len(self.symbols)} species symbols but {len(self.natsp0)} atom counts"
            )
        if len(self.symbols) > NSPECIES_MAX:
            raise InsodError(
                f"{len(self.symbols)} species; combsod is built for at most {NSPECIES_MAX}"
            )
        if sum(self.natsp0) != len(self.coords):
            raise InsodError(
                f"natsp0 sums to {sum(self.natsp0)} but {len(self.coords)} "
                "coordinates were given"
            )
        for symbol in self.symbols:
            if len(symbol) > SYMBOL_WIDTH:
                raise InsodError(
                    f"species symbol {symbol!r} is longer than the {SYMBOL_WIDTH} "
                    "characters INSOD stores"
                )
        if not 1 <= len(self.sptarget) <= NTARGET_MAX:
            raise InsodError(
                f"{len(self.sptarget)} target sites; INSOD supports 1 to {NTARGET_MAX}"
            )
        if len(self.nsubs) != len(self.sptarget) or len(self.newsymbols) != len(self.sptarget):
            raise InsodError("nsubs and newsymbol need one line per target site")
        for index, species in enumerate(self.sptarget):
            if not 1 <= species <= len(self.symbols):
                raise InsodError(
                    f"sptarget {species} is not a species index between 1 and "
                    f"{len(self.symbols)}"
                )
            counts, labels = self.nsubs[index], self.newsymbols[index]
            if len(counts) > NK_MAX:
                raise InsodError(
                    f"target {index + 1} has {len(counts)} substituent species; "
                    f"at most {NK_MAX} are supported"
                )
            if len(labels) != len(counts) + 1:
                raise InsodError(
                    f"target {index + 1} has {len(counts)} counts but "
                    f"{len(labels)} newsymbol entries; it needs one more label "
                    "than counts (the remaining species)"
                )
            for label in labels:
                if len(label) > NEWSYMBOL_WIDTH:
                    raise InsodError(
                        f"newsymbol {label!r} is longer than the {NEWSYMBOL_WIDTH} "
                        "characters INSOD stores"
                    )
        if any(n <= 0 for n in self.supercell):
            raise InsodError(f"supercell multipliers must be positive: {self.supercell}")
        if self.filer not in FILER_CHOICES:
            raise InsodError(
                f"FILER {self.filer} is not one of "
                + ", ".join(str(key) for key in sorted(FILER_CHOICES))
            )


def _coord(value: float) -> str:
    return f"{value:.6f}"


def render(data: Insod) -> str:
    """The INSOD text, comments and all."""
    data.validate()
    out: list[str] = []
    for line in data.provenance:
        out.append(f"# {line}" if line else "#")
    if data.provenance:
        out.append("")

    out += ["# Title", data.title, ""]
    out += ["# a, b, c, alpha, beta, gamma",
            " ".join(f"{value:.6f}" for value in data.cell), ""]
    out += ["# nsp: Number of species in the parent structure", str(len(data.symbols)), ""]
    out += ["# symbol(1:nsp): Atom symbols", " ".join(data.symbols), ""]
    out += ["# natsp0(1:nsp): Number of atoms per species "
            "(asymmetric unit is sufficient, full cell ok too)",
            " ".join(str(count) for count in data.natsp0), ""]
    out += ["# coords0: Fractional coordinates (one line with x_frac y_frac z_frac per atom)"]
    out += ["  ".join(_coord(value) for value in coord) for coord in data.coords]
    out += [""]
    out += ["# na, nb, nc: Supercell multipliers along a, b, c",
            " ".join(str(value) for value in data.supercell), ""]
    out += ["# sptarget: Index or indices of species to substitute "
            "(one entry per target site; up to 5 sites)",
            " ".join(str(value) for value in data.sptarget), ""]
    out += ["# nsubs: Substitution counts. One line per target site.",
            "#        One integer per new species (multiple for multi-nary, space-separated).",
            "#        Single site only: use X:Y to enumerate all levels from X to Y recursively."]
    out += [" ".join(str(count) for count in counts) for counts in data.nsubs]
    out += [""]
    out += ["# newsymbol: One line per target site. Each line lists k new-species symbols",
            "#            followed by the remaining-species symbol (k+1 symbols total).",
            "#            Prefix @NAME for a molecule (reads NAME.xyz); % for a vacancy "
            "(site omitted)."]
    out += [" ".join(labels) for labels in data.newsymbols]
    out += [""]
    out += ["# FILER: -1 none | 0 CIF | 1 GULP | 2 LAMMPS | 11 VASP | 12 CASTEP | 13 QE",
            str(data.filer)]
    # A trailing line after FILER: harmless to the reader, and the VASP path in
    # genersod has historically done one unconditional read past it.
    out += ["", "# end of INSOD"]
    return "\n".join(out) + "\n"


def write(path: Path | str, data: Insod) -> None:
    Path(path).write_text(render(data))


# ── reading ──────────────────────────────────────────────────────────────────

def data_lines(text: str) -> list[str]:
    """The lines the Fortran reader would consume.

    ``next_data_line`` in ``src/insod_reader.f90`` left-adjusts and trims each
    line, skips it when it is empty or starts with ``#``, and hands back the
    rest.  A ``#`` that is not the first non-blank character is *not* a comment
    there, so it is not one here either.
    """
    kept = []
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        kept.append(stripped)
    return kept


class _Cursor:
    """Data lines, consumed in order, with the field name in every error."""

    def __init__(self, lines: list[str], source: str) -> None:
        self.lines = lines
        self.source = source
        self.index = 0

    def take(self, what: str) -> str:
        if self.index >= len(self.lines):
            raise InsodError(f"{self.source}: ran out of data lines looking for {what}")
        line = self.lines[self.index]
        self.index += 1
        return line

    def ints(self, what: str, count: int | None = None) -> list[int]:
        line = self.take(what)
        try:
            values = [int(token) for token in line.split()]
        except ValueError:
            raise InsodError(f"{self.source}: could not read {what} as integers: {line!r}") from None
        if count is not None and len(values) != count:
            raise InsodError(
                f"{self.source}: {what} needs {count} values, found {len(values)}: {line!r}"
            )
        return values

    def floats(self, what: str, count: int | None = None) -> list[float]:
        line = self.take(what)
        try:
            values = [float(token.replace("D", "E").replace("d", "e"))
                      for token in line.split()]
        except ValueError:
            raise InsodError(f"{self.source}: could not read {what} as numbers: {line!r}") from None
        if count is not None and len(values) != count:
            raise InsodError(
                f"{self.source}: {what} needs {count} values, found {len(values)}: {line!r}"
            )
        return values


def parse(text: str, source: str = "INSOD") -> Insod:
    """An :class:`Insod` from the text of an INSOD file."""
    cursor = _Cursor(data_lines(text), source)

    title = cursor.take("the title line")
    cell = tuple(cursor.floats("the cell parameters", 6))
    nsp = cursor.ints("nsp", 1)[0]
    if nsp < 1:
        raise InsodError(f"{source}: nsp is {nsp}; it must be at least 1")
    symbols = cursor.take("the species symbols").split()
    if len(symbols) != nsp:
        raise InsodError(
            f"{source}: nsp is {nsp} but {len(symbols)} symbols were given: {symbols}"
        )
    natsp0 = cursor.ints("natsp0", nsp)

    coords = []
    for atom in range(sum(natsp0)):
        values = cursor.floats(f"coordinates of atom {atom + 1}", 3)
        coords.append((values[0], values[1], values[2]))

    supercell = tuple(cursor.ints("the supercell multipliers", 3))
    sptarget = cursor.ints("sptarget")
    ntarget = len(sptarget)

    nsubs: list[list] = []
    for target in range(ntarget):
        line = cursor.take(f"nsubs for target {target + 1}")
        entries: list = []
        for token in line.split():
            if ":" in token:
                entries.append(token)
            else:
                try:
                    entries.append(int(token))
                except ValueError:
                    raise InsodError(
                        f"{source}: could not read nsubs for target {target + 1}: {line!r}"
                    ) from None
        nsubs.append(entries)

    newsymbols = [cursor.take(f"newsymbol for target {target + 1}").split()
                  for target in range(ntarget)]
    filer = cursor.ints("FILER", 1)[0]

    data = Insod(
        title=title,
        cell=cell,
        symbols=symbols,
        natsp0=natsp0,
        coords=coords,
        supercell=supercell,
        sptarget=sptarget,
        nsubs=nsubs,
        newsymbols=newsymbols,
        filer=filer,
    )
    data.validate()
    return data


def read(path: Path | str) -> Insod:
    """Read an INSOD file."""
    path = Path(path)
    try:
        text = path.read_text(errors="replace")
    except OSError as exc:
        raise InsodError(f"could not read {path}: {exc}") from exc
    return parse(text, source=str(path))
