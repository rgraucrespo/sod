"""``probabilities.dat``: the ensemble weights, as ``statsod`` computed them.

SOD's statistical mechanics lives in ``src/statsod.f90``, and this file is where
it surfaces.  For each temperature in ``TEMPERATURES`` it writes one block::

    Temperature=    300.0000
             m  omega(m)    Erel(m)/eV              p(m)     p(m)/omega(m)
             1        48  0.287450E-01    2.10192000E-01    4.37900000E-03

``omega`` is the degeneracy, ``Erel`` the energy relative to the minimum, ``p``
the degeneracy-weighted probability of the representative, and ``p/omega`` the
probability of any single configuration within it.  A final ``Infinite
Temperature Limit`` block always follows.

Reading this rather than recomputing it is deliberate, and is the rule in
``AGENTS.md``: degeneracies and Boltzmann weighting stay in the compiled side,
because a second implementation is a second thing to keep correct.  It also
means a Metropolis-sampled ``ENSEMBLE`` is handled without this module knowing
what one is -- ``statsod`` switches to ``Omega/sum(Omega)`` at the sampling
temperature and says so in the file, which :attr:`Probabilities.metropolis`
carries through.

The file is a *derived* product, so anything using it must worry about staleness
rather than assume freshness; :func:`check_fresh` compares it against the
``ENERGIES`` it was computed from.

Before 0.93 ``p(m)`` was written with four decimal places, which floors any
probability below 5e-5 to zero and makes the column unusable for a large
ensemble.  :func:`read` refuses a block whose probabilities do not sum to one,
which is what such a file looks like from here.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path


class ProbabilitiesError(ValueError):
    """Raised for a probabilities.dat that cannot be used as ensemble weights."""


TEMPERATURE_RE = re.compile(r"^Temperature\s*=\s*(?P<value>[-+0-9.eEdD]+)")
INFINITE_RE = re.compile(r"^Infinite Temperature Limit", re.IGNORECASE)
METROPOLIS_RE = re.compile(r"Metropolis sampling temperature \(K\)\s*:\s*([-+0-9.eEdD]+)")

# gcstatsod heads each block with three lines rather than one, and labels the
# infinite-temperature block "Ideal disorder limit" where statsod says
# "Infinite Temperature Limit".
GC_TEMPERATURE_RE = re.compile(r"^\s*Temperature\s*:\s*T\s*=\s*([-+0-9.eEdD]+)", re.MULTILINE)
GC_MU_RE = re.compile(r"^\s*Chemical potential\s*:\s*mu\s*=\s*([-+0-9.eEdD]+)")
GC_X_RE = re.compile(r"^\s*Composition\s*:\s*x\s*=\s*([-+0-9.eEdD]+)")
GC_IDEAL_RE = re.compile(r"^\s*Ideal disorder limit", re.IGNORECASE | re.MULTILINE)

# statsod normalises to one, so anything further out than this is not rounding.
SUM_TOLERANCE = 1.0e-6


@dataclass
class Row:
    """One configuration's weight at one temperature."""

    index: int
    degeneracy: int
    energy: float                   # relative to the minimum, eV
    probability: float              # P_i, the representative's weight
    per_configuration: float        # P_i / omega_i
    level: int | None = None        # substitution count, grand-canonical only


@dataclass
class Block:
    """All configurations at one temperature."""

    temperature: float | None       # None for the infinite-temperature limit
    rows: list[Row]
    chemical_potential: float | None = None    # grand-canonical only
    composition: float | None = None           # as gcstatsod reported it

    @property
    def label(self) -> str:
        return "infinite" if self.temperature is None else f"{self.temperature:g} K"

    def total(self) -> float:
        return sum(row.probability for row in self.rows)

    def mean_level(self) -> float | None:
        """<n>, the ensemble-averaged substitution count.

        Meaningful only grand-canonically, where the level varies; ``None``
        when the rows carry no level, which is the canonical case and where the
        count is fixed by the level directory anyway.
        """
        if any(row.level is None for row in self.rows):
            return None
        return sum(row.level * row.probability for row in self.rows)


@dataclass
class Probabilities:
    """A whole probabilities.dat."""

    blocks: list[Block]
    metropolis: float | None        # sampling temperature, if this was an MC ensemble
    source: str
    kind: str = "canonical"         # or "grand-canonical"

    @property
    def temperatures(self) -> list[float]:
        return [block.temperature for block in self.blocks if block.temperature is not None]

    def at(self, temperature: float | None, tolerance: float = 1.0e-6) -> Block:
        """The block for *temperature*; None asks for the infinite-T limit.

        There is no interpolation.  ``statsod`` evaluates the temperatures in
        ``TEMPERATURES`` and no others, so a temperature that is not in the file
        is a request to edit ``TEMPERATURES`` and rerun ``sod_stat.sh`` -- said
        plainly, rather than answered with a number nothing computed.
        """
        for block in self.blocks:
            if temperature is None and block.temperature is None:
                return block
            if temperature is not None and block.temperature is not None:
                if abs(block.temperature - temperature) <= tolerance:
                    return block
        available = ", ".join(f"{value:g}" for value in self.temperatures) or "none"
        wanted = "the infinite-temperature limit" if temperature is None else f"{temperature:g} K"
        raise ProbabilitiesError(
            f"{self.source} holds no block for {wanted}. It has: {available} "
            "(and the infinite-temperature limit). Add the temperature to "
            "TEMPERATURES and rerun sod_stat.sh."
        )


# Fortran omits the "E" of an exponent once it needs three digits unless the
# format says otherwise, so a very small probability can reach us as
# "5.63272447-303".  statsod writes es16.8e3 since 0.93 and does not do this,
# but a file from an older build still parses rather than aborting a run.
_HEADLESS_EXPONENT = re.compile(r"^([-+]?[0-9]*\.?[0-9]+)([-+][0-9]{2,3})$")


def _float(token: str, what: str, source: str) -> float:
    text = token.replace("D", "E").replace("d", "e")
    try:
        return float(text)
    except ValueError:
        pass
    match = _HEADLESS_EXPONENT.match(text)
    if match:
        try:
            return float(f"{match.group(1)}E{match.group(2)}")
        except ValueError:
            pass
    raise ProbabilitiesError(f"{source}: could not read {what}: {token!r}")


def parse(text: str, source: str = "probabilities.dat") -> Probabilities:
    """A :class:`Probabilities` from the text of the file."""
    blocks: list[Block] = []
    metropolis = None
    current: Block | None = None

    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        match = METROPOLIS_RE.search(line)
        if match:
            metropolis = _float(match.group(1), "the Metropolis sampling temperature", source)
            continue
        if line.startswith("Temperature"):
            match = TEMPERATURE_RE.match(line)
            if not match:
                # An unreadable header must not let its rows be taken for a
                # continuation of the block above, which would double that
                # block's weights and still look like a valid average.
                if GC_TEMPERATURE_RE.match(line):
                    raise ProbabilitiesError(
                        f"{source} is a grand-canonical probabilities.dat "
                        "written by gcstatsod, being read as a canonical one. "
                        "Use parse_grand_canonical, or read() which chooses."
                    )
                raise ProbabilitiesError(
                    f"{source}: cannot read the temperature from {line!r}. A "
                    "field overflowing to asterisks is what this looks like; "
                    "rebuild SOD and rerun sod_stat.sh."
                )
            current = Block(temperature=_float(match.group("value"), "a temperature", source),
                            rows=[])
            blocks.append(current)
            continue
        if INFINITE_RE.match(line):
            current = Block(temperature=None, rows=[])
            blocks.append(current)
            continue
        if current is None:
            continue                            # the min/max energy preamble
        tokens = line.split()
        if len(tokens) != 5 or not tokens[0].lstrip("-").isdigit():
            continue                            # the column header
        current.rows.append(
            Row(
                index=int(tokens[0]),
                degeneracy=int(tokens[1]),
                energy=_float(tokens[2], "Erel", source),
                probability=_float(tokens[3], "p(m)", source),
                per_configuration=_float(tokens[4], "p(m)/omega(m)", source),
            )
        )

    if not blocks:
        raise ProbabilitiesError(
            f"{source}: no temperature blocks found. Is this a probabilities.dat "
            "written by statsod?"
        )
    for block in blocks:
        if not block.rows:
            raise ProbabilitiesError(f"{source}: the {block.label} block has no rows")
        total = block.total()
        if abs(total - 1.0) > SUM_TOLERANCE:
            raise ProbabilitiesError(
                f"{source}: the probabilities in the {block.label} block sum to "
                f"{total:.8f}, not 1. SOD before 0.93 wrote p(m) with four decimal "
                "places, which rounds small probabilities to zero; rebuild SOD and "
                "rerun sod_stat.sh to get a file that can be averaged with."
            )
    return Probabilities(blocks=blocks, metropolis=metropolis, source=source)


def parse_grand_canonical(text: str, source: str = "probabilities.dat") -> Probabilities:
    """A :class:`Probabilities` from a ``gcstatsod`` probabilities.dat.

    The grand-canonical file differs from the canonical one in three ways that
    matter here.  Its blocks are headed by three lines (temperature, chemical
    potential, composition) rather than one.  Its rows are indexed by ``(n, m)``
    -- level, then configuration within that level's ``ENSEMBLE`` -- because the
    ensemble spans every level in the ``INGC`` range.  And the
    infinite-temperature block is called "Ideal disorder limit", whose rows
    carry no ``E-n*mu`` column and so have six fields rather than seven.

    The cumulative ``prob(n,T)`` table between blocks has two fields and is
    skipped by the same width test.
    """
    blocks: list[Block] = []
    current: Block | None = None

    for raw in text.splitlines():
        line = raw.strip()
        if not line or set(line) <= {"_", "-"}:
            continue
        match = GC_TEMPERATURE_RE.match(line)
        if match:
            current = Block(temperature=_float(match.group(1), "a temperature", source),
                            rows=[])
            blocks.append(current)
            continue
        if GC_IDEAL_RE.match(line):
            current = Block(temperature=None, rows=[])
            blocks.append(current)
            continue
        if current is not None:
            match = GC_MU_RE.match(line)
            if match:
                current.chemical_potential = _float(match.group(1), "mu", source)
                continue
            match = GC_X_RE.match(line)
            if match:
                current.composition = _float(match.group(1), "the composition", source)
                continue
        if current is None:
            continue
        tokens = line.split()
        if len(tokens) not in (6, 7) or not tokens[0].lstrip("-").isdigit():
            continue                            # column headers, cumulative table
        if not tokens[1].lstrip("-").isdigit():
            continue
        # finite T:  n m omega E  E-n*mu  p  p/omega
        # ideal:     n m omega E          p  p/omega
        probability, per_configuration = tokens[-2], tokens[-1]
        current.rows.append(
            Row(
                index=int(tokens[1]),
                degeneracy=int(tokens[2]),
                energy=_float(tokens[3], "E(n,m)", source),
                probability=_float(probability, "prob(n,m,T)", source),
                per_configuration=_float(per_configuration, "prob/omega", source),
                level=int(tokens[0]),
            )
        )

    if not blocks:
        raise ProbabilitiesError(
            f"{source}: no temperature blocks found. Is this a probabilities.dat "
            "written by gcstatsod?"
        )
    for block in blocks:
        if not block.rows:
            raise ProbabilitiesError(f"{source}: the {block.label} block has no rows")
        total = block.total()
        if abs(total - 1.0) > SUM_TOLERANCE:
            raise ProbabilitiesError(
                f"{source}: the probabilities in the {block.label} block sum to "
                f"{total:.8f}, not 1. gcstatsod before 0.93 wrote them with six "
                "significant figures, which does not survive the row count of a "
                "grand-canonical ensemble; rebuild SOD and rerun sod_gcstat.sh."
            )
    return Probabilities(blocks=blocks, metropolis=None, source=source,
                         kind="grand-canonical")


def is_grand_canonical(text: str) -> bool:
    """Whether this is a gcstatsod file rather than a statsod one."""
    return bool(GC_TEMPERATURE_RE.search(text) or GC_IDEAL_RE.search(text))


def read(path: Path | str) -> Probabilities:
    """Read a probabilities.dat file, canonical or grand-canonical."""
    path = Path(path)
    try:
        text = path.read_text(errors="replace")
    except OSError as exc:
        raise ProbabilitiesError(f"could not read {path}: {exc}") from exc
    if is_grand_canonical(text):
        return parse_grand_canonical(text, source=str(path))
    return parse(text, source=str(path))


def check_fresh(probabilities_path: Path, energies_path: Path) -> str | None:
    """Warn if probabilities.dat predates the ENERGIES it was computed from.

    Returns the warning text, or None when the file is newer.  A derived file
    that has fallen behind its input is the failure mode worth guarding: the
    average comes out plausible, and wrong, with nothing on screen to say so.
    """
    probabilities_path = Path(probabilities_path)
    energies_path = Path(energies_path)
    if not probabilities_path.is_file() or not energies_path.is_file():
        return None
    if probabilities_path.stat().st_mtime >= energies_path.stat().st_mtime:
        return None
    return (
        f"{probabilities_path} is older than {energies_path}. It was computed "
        "from an earlier set of energies; rerun sod_stat.sh before trusting "
        "this average."
    )
