"""The INGC file: what a grand-canonical analysis is over.

Read by ``gcstatsod`` and written by hand beside the ``nXX`` levels, in a
directory of its own -- ``examples/example05`` has ``x250/``, ``x750/`` and
``test_gcstat/``.  Its data lines follow the same rule as INSOD's: strip the
line, skip it if it is blank or starts with ``#``, and take what is left in a
fixed order::

    nsubsmin nsubsmax
    x <value>   |   mu <value>
    lambda                      -- stress-corrections flag
    v0 v1 bv                    -- volume variation with x
    bm0 bm1 bb                  -- bulk modulus variation with x

Only the first two lines matter to ``sod2cif``: the range says which levels
make up the ensemble, and whether the run was specified by composition or by
chemical potential is worth reporting back.  The rest is read so that a
malformed file is refused here rather than halfway through ``gcstatsod``.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


class IngcError(ValueError):
    """Raised for an INGC that gcstatsod would reject or misread."""


@dataclass
class Ingc:
    """What an INGC states."""

    nsubsmin: int
    nsubsmax: int
    constraint: str                 # "x" or "mu"
    value: float
    stress_corrections: int | None = None

    @property
    def levels(self) -> range:
        return range(self.nsubsmin, self.nsubsmax + 1)


def data_lines(text: str) -> list[str]:
    """The lines gcstatsod would consume: no blanks, no ``#`` comments."""
    return [line.strip() for line in text.splitlines()
            if line.strip() and not line.strip().startswith("#")]


def parse(text: str, source: str = "INGC") -> Ingc:
    lines = data_lines(text)
    if len(lines) < 2:
        raise IngcError(
            f"{source}: expected at least a 'nsubsmin nsubsmax' line and an "
            f"'x <value>' or 'mu <value>' line, found {len(lines)} data lines"
        )
    try:
        nsubsmin, nsubsmax = (int(token) for token in lines[0].split()[:2])
    except ValueError:
        raise IngcError(
            f"{source}: could not read 'nsubsmin nsubsmax' from {lines[0]!r}"
        ) from None
    if nsubsmin > nsubsmax:
        raise IngcError(
            f"{source}: nsubsmin {nsubsmin} is above nsubsmax {nsubsmax}"
        )
    if nsubsmin < 0:
        raise IngcError(f"{source}: nsubsmin {nsubsmin} is negative")

    fields = lines[1].split()
    if len(fields) < 2 or fields[0].lower() not in ("x", "mu"):
        raise IngcError(
            f"{source}: line 2 must be 'x <value>' or 'mu <value>', found "
            f"{lines[1]!r}"
        )
    try:
        value = float(fields[1])
    except ValueError:
        raise IngcError(
            f"{source}: could not read the {fields[0]} value from {lines[1]!r}"
        ) from None

    stress = None
    if len(lines) > 2:
        try:
            stress = int(lines[2].split()[0])
        except (ValueError, IndexError):
            stress = None

    return Ingc(nsubsmin=nsubsmin, nsubsmax=nsubsmax,
                constraint=fields[0].lower(), value=value,
                stress_corrections=stress)


def read(path: Path | str) -> Ingc:
    """Read an INGC file."""
    path = Path(path)
    try:
        text = path.read_text(errors="replace")
    except OSError as exc:
        raise IngcError(f"could not read {path}: {exc}") from exc
    return parse(text, source=str(path))
