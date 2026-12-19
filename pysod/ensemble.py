"""The ENSEMBLE file: inequivalent configurations and their degeneracies.

Written by ``write_ensemble`` in ``src/ensemble_io.f90`` (format version 3, the
file called ``OUTSOD`` before v0.80).  ``paths.ensemble_config_count`` already
reads the one number a calculator-side tool needs; this reads the whole thing,
which is what anything averaging over the ensemble requires.

The shape::

    Enumerated ensemble: 13 configurations; sum_degeneracies = 784
    8 La sites -> 2 Sr 6 La
    8 Fe sites -> 2 Mn 6 Fe
    # Configuration  Degeneracy  Sr_positions  Mn_positions
    1 48 1 2 9 10

One target line per substitution target, listing the site count, the species
being substituted, and then alternating count/symbol pairs of which the **last
is the remaining species** and the rest are the substituents.  Data rows are the
configuration index, its degeneracy, and then the occupied positions: for each
target, for each substituent species, that species' count of indices, in the
order the target lines declare.

Positions are numbered **globally** over the supercell atom list, not within a
target -- ``global = local + atini_t(t) - 1`` -- so a two-target project with
eight sites each numbers the second target's sites 9 to 16.  Converting them to
the per-target numbering EQMATRIX uses is the caller's job, since only the
caller knows ``atini_t``; see ``eqmatrix.offsets``.

Line 1 also states how the ensemble was produced: ``Enumerated``, ``Uniform
random`` or ``Metropolis``.  That matters downstream because a Metropolis
ensemble already carries the Boltzmann weight in its degeneracies, and
``statsod`` treats it differently; :attr:`Ensemble.kind` carries it so a caller
cannot silently average a biased sample as though it were an enumeration.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path


class EnsembleError(ValueError):
    """Raised for an ENSEMBLE this reader cannot use."""


HEADER_RE = re.compile(
    r"^(?P<kind>.+?)\s+ensemble(?:\s*\((?P<temperature>[^)]*)\))?\s*:\s*"
    r"(?P<count>\d+)\s+configurations",
    re.IGNORECASE,
)

TARGET_RE = re.compile(
    r"^(?P<npos>\d+)\s+(?P<parent>\S+)\s+sites\s*->\s*(?P<rest>.+)$"
)


@dataclass
class Target:
    """One substitution target, as the ENSEMBLE header describes it."""

    npos: int                       # sites of this target in the supercell
    parent: str                     # species being substituted
    substituents: list[str]         # new species, in column order
    counts: list[int]               # how many of each substituent
    remaining: str                  # symbol of what is left
    remaining_count: int


@dataclass
class Configuration:
    """One inequivalent configuration."""

    index: int
    degeneracy: int
    positions: list[list[int]]      # per target, per substituent, flattened
                                    # into one list per (target, substituent)
                                    # in column order; global 1-based indices


@dataclass
class Ensemble:
    """An ENSEMBLE file."""

    kind: str                       # "enumerated", "uniform random", "metropolis"
    temperature: float | None       # Metropolis sampling temperature, if stated
    targets: list[Target]
    configurations: list[Configuration]
    declared_count: int
    declared_sum_degeneracies: int | None

    @property
    def columns(self) -> list[tuple[int, int]]:
        """(target index, substituent index) for each positions column."""
        out = []
        for t, target in enumerate(self.targets):
            for k in range(len(target.substituents)):
                out.append((t, k))
        return out

    def sum_degeneracies(self) -> int:
        return sum(config.degeneracy for config in self.configurations)


def _parse_target(line: str, source: str) -> Target:
    match = TARGET_RE.match(line)
    if not match:
        raise EnsembleError(
            f"{source}: expected a target line like '8 La sites -> 2 Sr 6 La', "
            f"found {line!r}"
        )
    tokens = match.group("rest").split()
    if len(tokens) < 2 or len(tokens) % 2:
        raise EnsembleError(
            f"{source}: target line must alternate count and symbol after '->': {line!r}"
        )
    counts, symbols = [], []
    for i in range(0, len(tokens), 2):
        try:
            counts.append(int(tokens[i]))
        except ValueError:
            raise EnsembleError(
                f"{source}: {tokens[i]!r} is not a substitution count in {line!r}"
            ) from None
        symbols.append(tokens[i + 1])
    return Target(
        npos=int(match.group("npos")),
        parent=match.group("parent"),
        substituents=symbols[:-1],
        counts=counts[:-1],
        remaining=symbols[-1],
        remaining_count=counts[-1],
    )


def parse(text: str, source: str = "ENSEMBLE") -> Ensemble:
    """An :class:`Ensemble` from the text of an ENSEMBLE file."""
    lines = text.splitlines()
    if not lines:
        raise EnsembleError(f"{source} is empty")

    header = HEADER_RE.match(lines[0].strip())
    if not header:
        raise EnsembleError(
            f"{source}: line 1 is not a version 3 ENSEMBLE header. Found "
            f"{lines[0].strip()!r}; expected something like 'Enumerated ensemble: "
            "97 configurations; sum_degeneracies = 10626'. Versions before 0.80 "
            "wrote OUTSOD in an older format, which this tool does not read."
        )
    kind = header.group("kind").strip().lower()
    temperature = None
    if header.group("temperature"):
        try:
            temperature = float(header.group("temperature").split()[0])
        except (ValueError, IndexError):
            temperature = None
    declared_count = int(header.group("count"))
    sum_match = re.search(r"sum_degeneracies\s*=\s*(\d+)", lines[0])
    declared_sum = int(sum_match.group(1)) if sum_match else None

    targets: list[Target] = []
    index = 1
    while index < len(lines):
        stripped = lines[index].strip()
        if not stripped:
            index += 1
            continue
        if stripped.startswith("#"):
            break
        targets.append(_parse_target(stripped, source))
        index += 1
    if not targets:
        raise EnsembleError(f"{source}: no target lines between the header and the data")

    # Skip the '# Configuration Degeneracy ...' column header if present.
    while index < len(lines) and (not lines[index].strip() or lines[index].lstrip().startswith("#")):
        index += 1

    width = sum(len(target.substituents) for target in targets)
    per_column = [count for target in targets for count in target.counts]
    expected = sum(per_column)

    configurations: list[Configuration] = []
    for row, line in enumerate(lines[index:], start=index + 1):
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        tokens = stripped.split()
        try:
            values = [int(token) for token in tokens]
        except ValueError:
            raise EnsembleError(
                f"{source} line {row}: non-integer entry in a data row: {stripped!r}"
            ) from None
        if len(values) != 2 + expected:
            raise EnsembleError(
                f"{source} line {row}: {len(values)} values, expected "
                f"{2 + expected} (index, degeneracy, and {expected} positions "
                f"from the target lines)"
            )
        positions: list[list[int]] = []
        cursor = 2
        for count in per_column:
            positions.append(values[cursor:cursor + count])
            cursor += count
        configurations.append(
            Configuration(index=values[0], degeneracy=values[1], positions=positions)
        )

    if len(configurations) != declared_count:
        raise EnsembleError(
            f"{source}: the header declares {declared_count} configurations but "
            f"{len(configurations)} data rows were read"
        )
    if declared_sum is not None:
        actual = sum(config.degeneracy for config in configurations)
        if actual != declared_sum:
            raise EnsembleError(
                f"{source}: the header declares sum_degeneracies = {declared_sum} "
                f"but the rows sum to {actual}"
            )
    if width != len(per_column):          # pragma: no cover - structural invariant
        raise EnsembleError(f"{source}: internal column bookkeeping disagrees")

    return Ensemble(
        kind=kind,
        temperature=temperature,
        targets=targets,
        configurations=configurations,
        declared_count=declared_count,
        declared_sum_degeneracies=declared_sum,
    )


def read(path: Path | str) -> Ensemble:
    """Read an ENSEMBLE file."""
    path = Path(path)
    try:
        text = path.read_text(errors="replace")
    except OSError as exc:
        raise EnsembleError(f"could not read {path}: {exc}") from exc
    return parse(text, source=str(path))
