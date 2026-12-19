"""Reading what ``statsod`` and ``gcstatsod`` wrote.

``thermodynamics.dat`` is the end of the canonical chain: one row per
temperature, with the Boltzmann-averaged internal energy, the free energy and
the configurational entropy of a level's ensemble.  It is written for people to
read, which is why it carries an ``Infinite`` row and a ``-`` where a free
energy would be meaningless, and that is exactly what makes it fiddly to parse
in a notebook cell.  So it is parsed here instead.

    from pysod import thermo
    table = thermo.read_thermodynamics(level / "thermodynamics.dat")
    table.energy_at(900.0)          # <E> in eV at 900 K
    table.infinite.energy           # the T -> infinity limit

``ave_data.dat`` is the other half of what ``statsod`` writes, and is there
whenever the level has a ``DATA`` file: the same Boltzmann weights applied to
whatever per-configuration observable the user put in it -- relaxed cell
parameters, by way of ``sod_cell2data.sh``, or anything else.

    data = thermo.read_ave_data(level)
    data.column_at(900.0)           # first DATA column, averaged, at 900 K

Nothing here computes anything.  The statistical mechanics stays in ``statsod``,
per the rule in AGENTS.md; this reads its answer back.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path

THERMODYNAMICS_FILE = "thermodynamics.dat"
AVE_DATA_FILE = "ave_data.dat"


@dataclass(frozen=True)
class ThermoRow:
    """One temperature: ``<E>``, ``F`` and ``S`` for that ensemble."""

    temperature: float              # K; math.inf for the infinite-T row
    energy: float                   # eV
    free_energy: float | None       # eV; None in the infinite-T row
    entropy: float                  # eV/K

    @property
    def infinite(self) -> bool:
        return math.isinf(self.temperature)


@dataclass
class Thermodynamics:
    """The rows of one ``thermodynamics.dat``, in the order they were written."""

    path: Path | None = None
    rows: list = field(default_factory=list)

    @property
    def finite(self) -> list:
        """Every row but the infinite-temperature limit."""
        return [row for row in self.rows if not row.infinite]

    @property
    def infinite(self) -> ThermoRow | None:
        for row in self.rows:
            if row.infinite:
                return row
        return None

    @property
    def temperatures(self) -> list:
        return [row.temperature for row in self.finite]

    def at(self, temperature: float) -> ThermoRow:
        """The row for exactly this temperature.

        Exactly, not nearest: the temperatures are the ones in ``TEMPERATURES``,
        and quietly answering a question about 900 K with the 1000 K row would
        be a plausible wrong number.  Pass ``float("inf")`` for the limit.
        """
        for row in self.rows:
            if row.temperature == temperature:
                return row
        available = ", ".join(
            "infinite" if row.infinite else f"{row.temperature:g}" for row in self.rows
        )
        raise KeyError(
            f"no row at T = {temperature:g} K in "
            f"{self.path or THERMODYNAMICS_FILE}; it holds {available}. "
            "Add it to TEMPERATURES and run sod_stat.sh again."
        )

    def energy_at(self, temperature: float) -> float:
        return self.at(temperature).energy


@dataclass(frozen=True)
class DataRow:
    """One temperature: the ensemble average of each column of ``DATA``."""

    temperature: float              # K; math.inf for the infinite-T row
    values: tuple                   # one average per DATA column, in order

    @property
    def infinite(self) -> bool:
        return math.isinf(self.temperature)


@dataclass
class AveragedData:
    """The rows of one ``ave_data.dat``, in the order they were written.

    ``DATA`` holds whatever observable the user put there -- cell parameters
    from ``sod_cell2data.sh``, or anything else -- so the columns have no names
    here any more than they do in the file.  Row *m* of ``DATA`` was
    configuration *m*, and these are its columns averaged over the ensemble
    with the same weights that produced ``thermodynamics.dat``.
    """

    path: Path | None = None
    rows: list = field(default_factory=list)

    @property
    def finite(self) -> list:
        """Every row but the infinite-temperature limit."""
        return [row for row in self.rows if not row.infinite]

    @property
    def infinite(self) -> DataRow | None:
        for row in self.rows:
            if row.infinite:
                return row
        return None

    @property
    def temperatures(self) -> list:
        return [row.temperature for row in self.finite]

    @property
    def columns(self) -> int:
        return len(self.rows[0].values) if self.rows else 0

    def at(self, temperature: float) -> DataRow:
        """The row for exactly this temperature, as :meth:`Thermodynamics.at`."""
        for row in self.rows:
            if row.temperature == temperature:
                return row
        available = ", ".join(
            "infinite" if row.infinite else f"{row.temperature:g}" for row in self.rows
        )
        raise KeyError(
            f"no row at T = {temperature:g} K in "
            f"{self.path or AVE_DATA_FILE}; it holds {available}. "
            "Add it to TEMPERATURES and run sod_stat.sh again."
        )

    def column_at(self, temperature: float, column: int = 0) -> float:
        """One averaged column at one temperature; columns count from zero."""
        values = self.at(temperature).values
        if not 0 <= column < len(values):
            raise IndexError(
                f"{self.path or AVE_DATA_FILE} has {len(values)} column(s); "
                f"asked for column {column}"
            )
        return values[column]


def parse_ave_data(text: str, path=None) -> AveragedData:
    """Parse the ``T`` plus *ncol* columns ``statsod`` writes to ave_data.dat.

    The header line is ``T    Average data`` and the table closes with an
    ``Infinite`` row, as ``thermodynamics.dat`` does.  The number of columns is
    whatever ``DATA`` had, so it is taken from the first row rather than
    assumed, and a row that disagrees with it is an error: a short row would
    silently shift the columns of a table whose meaning only the user knows.
    """
    table = AveragedData(path=Path(path) if path else None)
    for number, line in enumerate(text.splitlines(), start=1):
        fields = line.split()
        if not fields or line.lstrip().startswith("#"):
            continue
        if fields[0] == "T" or fields[0].startswith("T/K"):
            continue
        label = fields[0]
        try:
            temperature = math.inf if label.lower().startswith("inf") else float(label)
            values = tuple(float(value) for value in fields[1:])
        except ValueError:
            raise ValueError(
                f"{path or AVE_DATA_FILE}: line {number} is not an averaged "
                f"data row: {line.strip()!r}"
            ) from None
        if not values:
            raise ValueError(
                f"{path or AVE_DATA_FILE}: line {number} has a temperature and "
                f"no averages: {line.strip()!r}"
            )
        if table.rows and len(values) != table.columns:
            raise ValueError(
                f"{path or AVE_DATA_FILE}: line {number} has {len(values)} "
                f"column(s), but the table has {table.columns}: "
                f"{line.strip()!r}"
            )
        table.rows.append(DataRow(temperature=temperature, values=values))
    if not table.rows:
        raise ValueError(f"{path or AVE_DATA_FILE} holds no temperatures.")
    return table


def read_ave_data(path) -> AveragedData:
    """Read one ``ave_data.dat``."""
    path = Path(path)
    if path.is_dir():
        path = path / AVE_DATA_FILE
    if not path.is_file():
        raise FileNotFoundError(
            f"{path} not found. A level gets one when it has a DATA file -- "
            "sod_cell2data.sh writes one from CELL -- and sod_stat.sh has run."
        )
    return parse_ave_data(path.read_text(), path)


def parse_thermodynamics(text: str, path=None) -> Thermodynamics:
    """Parse the four columns ``statsod`` writes.

    The header line names them, an ``Infinite`` row closes the table, and that
    row's free energy is a bare ``-``.  Anything else that cannot be read as a
    row is an error naming the line rather than a row quietly dropped: a
    thermodynamics table with a missing temperature is the kind of gap that
    turns into a hole in a plot nobody notices.
    """
    table = Thermodynamics(path=Path(path) if path else None)
    for number, line in enumerate(text.splitlines(), start=1):
        fields = line.split()
        if not fields or fields[0].startswith("T/K") or line.lstrip().startswith("#"):
            continue
        if len(fields) < 4:
            raise ValueError(
                f"{path or THERMODYNAMICS_FILE}: line {number} has "
                f"{len(fields)} fields, expected 4: {line.strip()!r}"
            )
        label, energy, free_energy, entropy = fields[:4]
        try:
            temperature = math.inf if label.lower().startswith("inf") else float(label)
            row = ThermoRow(
                temperature=temperature,
                energy=float(energy),
                free_energy=None if free_energy.strip() == "-" else float(free_energy),
                entropy=float(entropy),
            )
        except ValueError:
            raise ValueError(
                f"{path or THERMODYNAMICS_FILE}: line {number} is not a "
                f"thermodynamics row: {line.strip()!r}"
            ) from None
        table.rows.append(row)
    if not table.rows:
        raise ValueError(f"{path or THERMODYNAMICS_FILE} holds no temperatures.")
    return table


def read_thermodynamics(path) -> Thermodynamics:
    """Read one ``thermodynamics.dat``."""
    path = Path(path)
    if path.is_dir():
        path = path / THERMODYNAMICS_FILE
    if not path.is_file():
        raise FileNotFoundError(
            f"{path} not found. Run sod_stat.sh in that level first."
        )
    return parse_thermodynamics(path.read_text(), path)


__all__ = [
    "ThermoRow", "Thermodynamics", "read_thermodynamics", "parse_thermodynamics",
    "DataRow", "AveragedData", "read_ave_data", "parse_ave_data",
    "THERMODYNAMICS_FILE", "AVE_DATA_FILE",
]
