"""Relaxed cell parameters into the ``DATA`` file ``statsod`` averages.

The cell extractors -- ``sod_vasp_cell.sh``, ``sod_gulp_cell.sh`` and
``sod_mace_run.sh -lattice`` -- write ``nXX/CELL``: one row per configuration,
in ``cYY`` order, holding the parameters that the lattice system leaves free
(``a V`` for cubic, ``a c V`` for tetragonal, and so on).  ``statsod`` averages
per-configuration observables over the ensemble's Boltzmann weights, but it
reads them from ``nXX/DATA``, which is the same table with its column count on
the first line.  This module is that step, and until it existed the README told
the user to do it by hand.

Which is a fair description of the work -- ``{ echo 2; cat CELL; } > DATA`` is
the whole of it -- but not of the risk.  DATA rows are positional, exactly as
CELL rows are: row *m* is configuration *m*, and ``statsod`` weights it by that
configuration's degeneracy.  A CELL that is short by one row does not produce
an average with one configuration missing, it produces every later row weighted
by the wrong degeneracy and a perfectly plausible average cell parameter.  So
coverage is checked against the level's ENSEMBLE before anything is written,
every level is validated before any is written, and a DATA that differs from
what this run would produce is refused rather than overwritten.

The averaging itself stays in ``statsod``, where the degeneracies and the
Boltzmann weights are; this reads the ENSEMBLE header for its configuration
count and nothing else.

Nothing here imports ase, numpy or torch: it is text in, text out.

:func:`convert` is the tool, and it is importable, so a notebook can run the
step without synthesising a command line::

    from pysod import cell2data, run
    cell2data.convert(project, lattice="cub")
    run.stat(project)                          # writes nXX/ave_data.dat
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import pysod.cell as sodcell
import pysod.paths as sodpaths
from pysod.paths import SodLayoutError

CELL_FILE = "CELL"
DATA_FILE = "DATA"


@dataclass
class LevelConversion:
    """What one level contributed: a file written, one already right, or nothing."""

    level: Path
    out: Path | None = None
    configurations: int = 0
    columns: int = 0
    lowest: float | None = None
    highest: float | None = None
    written: bool = False
    up_to_date: bool = False
    skipped: str | None = None
    # The text this level would write, held between the preflight and the write
    # so that every level can be validated before any is written.
    text: str | None = field(default=None, repr=False)


@dataclass
class Conversion:
    """The whole run: one entry per level."""

    root: Path
    source: str
    out: str
    lattice: str | None = None
    levels: list[LevelConversion] = field(default_factory=list)

    @property
    def written(self) -> list[LevelConversion]:
        return [entry for entry in self.levels if entry.written]

    @property
    def reused(self) -> list[LevelConversion]:
        return [entry for entry in self.levels if entry.up_to_date]

    @property
    def produced(self) -> list[LevelConversion]:
        """Levels that have a DATA because of this run, written now or already."""
        return [entry for entry in self.levels if entry.out is not None]


def prepare_level(level: Path, source: str, out_name: str, lattice: str | None,
                  force: bool) -> LevelConversion:
    """Read and validate one level's CELL, and decide what it needs.

    Nothing is written here.  A level with no CELL is skipped -- not every
    level of a project need have had its cells extracted -- but a CELL that is
    there and does not cover the level is an error, because the alternative is
    a misaligned average.
    """
    path = level / source
    if not path.is_file():
        return LevelConversion(level=level, skipped=f"no {source}")

    rows = sodcell.read_cell_file(path, lattice)
    expected = sodpaths.ensemble_config_count(level / "ENSEMBLE")
    if len(rows) != expected:
        raise SodLayoutError(
            f"{level.name}/{source} has {len(rows)} row(s) but the level's "
            f"ENSEMBLE has {expected} configuration(s). {out_name} rows are "
            "positional, so this level cannot be converted -- re-extract the "
            "cells once every configuration has been calculated."
        )

    ncol = len(rows[0])
    lines = [f"{ncol}"]
    for row in rows:
        lines.append(sodcell.format_row(row))
    text = "\n".join(lines) + "\n"

    first = [row[0] for row in rows]
    destination = level / out_name
    entry = LevelConversion(
        level=level, out=destination, configurations=len(rows), columns=ncol,
        lowest=min(first), highest=max(first),
    )
    if destination.exists() and not force:
        try:
            already = destination.read_text() == text
        except OSError:
            already = False
        if not already:
            raise SodLayoutError(
                f"{destination} already exists and is not what this run would "
                f"write.\n       {out_name} can hold any observable, so this "
                "may well be data that has nothing to do with the cell.\n"
                f"       Move it aside, or pass -force to overwrite it."
            )
        entry.up_to_date = True
        return entry
    entry.text = text
    return entry


def convert(root, levels=None, *, source: str = CELL_FILE, out: str = DATA_FILE,
            lattice: str | None = None, force: bool = False,
            say=print) -> Conversion:
    """Convert each level's ``CELL`` into the ``DATA`` file ``statsod`` reads.

    ``levels`` defaults to every ``nXX/`` in the project.  *lattice* is
    optional and only checks the column count: CELL does not record which
    lattice system wrote it.  Returns a :class:`Conversion`; a level whose DATA
    is already exactly what this run would write is left alone, and a level
    with no CELL is skipped explicitly.
    """
    root = Path(root)
    levels = sodpaths.levels_of(root, levels)
    if out == source:
        raise SodLayoutError(
            f"-out and -file are both {out!r}; the input would be overwritten"
        )

    say(f"Converting {source} to {out} in {len(levels)} level(s) under {root}")

    conversion = Conversion(root=root, source=source, out=out, lattice=lattice)
    for level in levels:
        conversion.levels.append(
            prepare_level(level, source, out, lattice, force))

    if not conversion.produced:
        raise SodLayoutError(
            f"no level produced a {out} file: no {source} found. Extract the "
            "cell parameters first -- sod_vasp_cell.sh, sod_gulp_cell.sh, or "
            "sod_mace_run.sh -relaxcell -lattice <system>."
        )

    # Everything validated, so the writes below cannot stop half way for a
    # reason this tool is responsible for.
    for entry in conversion.levels:
        if entry.skipped:
            say(f"  {entry.level.name}: {entry.skipped}. Nothing written.")
            continue
        if entry.up_to_date:
            say(f"  {entry.level.name}/{out} is already what this run would "
                f"write; left alone.")
            continue
        entry.out.write_text(entry.text)
        entry.written = True
        say(
            f"  wrote {entry.level.name}/{out}: {entry.configurations} "
            f"configurations x {entry.columns} column(s), first column from "
            f"{entry.lowest:.6g} to {entry.highest:.6g}"
        )

    say(
        f"\n{len(conversion.written)} {out} file(s) written"
        + (f", {len(conversion.reused)} already up to date"
           if conversion.reused else "")
        + "."
    )
    return conversion


__all__ = [
    "Conversion", "LevelConversion", "convert", "prepare_level",
    "CELL_FILE", "DATA_FILE",
]
