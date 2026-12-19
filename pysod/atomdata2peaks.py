"""Per-atom values into the peak list ``peaks2spec`` broadens.

Two file formats carry the same numbers at different points of the spectra
workflow, and this module is the step between them.

``nXX/cYY/ATOMDATA`` names the atom each value belongs to: two columns, a
1-based atom index and a value, sparse in both atoms and configurations,
because the point of ``sod_mace_trainlocal.sh`` is to train on the fraction of
configurations somebody actually ran the DFT for.  Its output,
``ATOMDATA_PRED``, is the same format filled in for every atom of every
trained element.

Both may be present in the same configuration, and then the calculated value
is the better one: the surrogate was fitted to it, so using the prediction in
its place substitutes a fitted number for the number it was fitted to and adds
the model's error to a configuration that did not need it.  ``source``
therefore takes a preference list, and the first name that exists is the one
each configuration contributes::

    convert(project, source="ATOMDATA,ATOMDATA_PRED")

reads the DFT labels wherever they were calculated and falls back to the
predictions everywhere else.  The default remains ``ATOMDATA_PRED`` alone, so
nothing changes for a caller that does not ask.  Note that the two files must
agree on how many values a configuration carries, since PEAKS is rectangular;
a sparse ATOMDATA that labels only some of the target atoms will be caught by
the rectangularity check rather than silently padded.

``nXX/PEAKS`` names nothing: one line per configuration, one number per peak,
read positionally by ``peaks2spec`` (``sod_p2s.sh``) and broadened into
``SPECTRA``/``XSPEC``, which ``statsod`` then averages over the ensemble with
its degeneracies.  A level is a fixed composition, so every configuration in it
has the same number of target atoms and the file is rectangular.

So the conversion is: sort each configuration's values by atom index, drop the
index, write one line per configuration in ``cYY`` order.  What makes it worth
a tool rather than a shell one-liner is that PEAKS rows are positional, exactly
as ``nXX/CELL`` rows are -- a single missing configuration does not leave a gap,
it shifts every later row onto the wrong configuration and the wrong degeneracy,
and the resulting average spectrum looks perfectly plausible.  Coverage is
therefore checked against the level's ENSEMBLE before anything is written, and
a level that is not complete produces an error rather than a file.

Degeneracies and Boltzmann weights stay where they belong, in ``statsod``; this
reads the ENSEMBLE header for its configuration count and nothing else.

Nothing here imports ase, numpy or torch: it is text in, text out, and runs
under any Python 3 the user already has.

:func:`convert` is the tool, and it is importable: it takes arguments and
returns a :class:`Conversion`, so a notebook can run the step without
synthesising a command line.  ``pysod.cli.atomdata2peaks`` is the command-line
skin over it.

    from pysod import atomdata2peaks
    done = atomdata2peaks.convert(project)
    done.span                      # the value range across every level

Converting twice is harmless by design.  The expensive tools compare a recorded
signature to decide whether their work is already done, because redoing it costs
GPU hours; here redoing it costs a file read, so the result itself is the
comparison: a ``PEAKS`` identical to what this run would write is left alone and
reported as up to date, and one that *differs* is a real collision and is refused
without ``force``.  The safety property is the same -- nothing is overwritten
silently -- and it is checked more exactly than a signature could.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import pysod.paths as sodpaths
import pysod.structures as sodstructures
from pysod.paths import SodLayoutError

PEAKS_FILE = "PEAKS"


@dataclass
class LevelConversion:
    """What one level contributed: a file written, one already right, or nothing."""

    level: Path
    out: Path | None = None
    configurations: int = 0
    peaks: int = 0
    lowest: float | None = None
    highest: float | None = None
    written: bool = False
    up_to_date: bool = False
    skipped: str | None = None
    # How many configurations each input filename supplied, in preference
    # order. One entry unless a preference list was given and the level is
    # mixed, which is the normal case once some configurations have DFT.
    sources: dict[str, int] = field(default_factory=dict)
    # The text this level would write, held between the preflight and the write
    # so that every level can be validated before any is written. Out of the
    # repr because it is the whole file.
    text: str | None = field(default=None, repr=False)


@dataclass
class Conversion:
    """The whole run: one entry per level, and the value range across them."""

    root: Path
    source: str
    out: str
    levels: list[LevelConversion] = field(default_factory=list)
    sources: tuple[str, ...] = ()

    @property
    def written(self) -> list[LevelConversion]:
        return [entry for entry in self.levels if entry.written]

    @property
    def reused(self) -> list[LevelConversion]:
        return [entry for entry in self.levels if entry.up_to_date]

    @property
    def produced(self) -> list[LevelConversion]:
        """Levels that have a PEAKS because of this run, written now or already."""
        return [entry for entry in self.levels if entry.out is not None]

    @property
    def span(self) -> tuple[float | None, float | None]:
        values = [e for e in self.produced if e.lowest is not None]
        if not values:
            return None, None
        return min(e.lowest for e in values), max(e.highest for e in values)


def format_value(value: float) -> str:
    """The shortest text that reads back as the same double.

    ``peaks2spec`` reads PEAKS with a list-directed Fortran read, which accepts
    both a plain decimal and an E exponent, so repr's shortest round-trip form
    is safe as it stands; only the exponent letter is uppercased, for compilers
    that predate the lowercase spelling.  Rounding to a fixed number of decimals
    instead would quietly cap the precision of a property whose scale we do not
    know -- ppm and eV do not want the same one.
    """
    return repr(value).replace("e", "E")


def read_level(level: Path, filenames) -> list[tuple[int, Path, dict[int, float], str]]:
    """Every configuration of one level, in ascending cYY order.

    ``filenames`` is a preference list: each configuration contributes the
    first of them that it has, so a level where some configurations were
    calculated and the rest predicted converts in one pass.  The name chosen is
    returned alongside the values, because which configurations came from which
    file is worth reporting and worth recording.

    The ENSEMBLE is consulted for its configuration count only.  A missing
    ``cYY/`` directory, a configuration with none of the input files, or a
    count that disagrees with the ENSEMBLE is an error: coverage cannot be
    partial when the output is positional.
    """
    expected = sodpaths.ensemble_config_count(level / "ENSEMBLE")
    found = dict(sodpaths.config_dirs(level))
    missing = [m for m in range(1, expected + 1) if m not in found]
    if missing:
        raise SodLayoutError(
            f"{level.name}: {len(missing)} of {expected} configuration "
            f"directories are missing (first: c{missing[0]}). PEAKS rows are "
            "positional, so a partial level cannot be written."
        )

    rows = []
    absent = []
    for m in range(1, expected + 1):
        for filename in filenames:
            path = found[m] / filename
            if not path.is_file():
                continue
            labels = sodstructures.read_atomdata(
                path, None, context=f"{level.name}/{found[m].name}"
            )
            rows.append((m, found[m], labels.values, filename))
            break
        else:
            absent.append(found[m].name)

    if absent:
        names = " or ".join(filenames)
        raise SodLayoutError(
            f"{level.name}: {len(absent)} of {expected} configurations have no "
            f"{names} (first: {absent[0]}). PEAKS rows are positional, so a "
            "partial level cannot be written -- predict the whole level first, "
            "or point -file at a file that covers it."
        )
    return rows


def check_rectangular(level: Path, rows) -> int:
    """All configurations of a level must carry the same number of values."""
    counts = {len(values) for _, _, values, _ in rows}
    if len(counts) > 1:
        by_count: dict[int, tuple[str, str]] = {}
        for _, directory, values, origin in rows:
            by_count.setdefault(len(values), (directory.name, origin))
        detail = ", ".join(
            f"{by_count[n][0]} has {n} (from {by_count[n][1]})"
            for n in sorted(by_count)
        )
        mixed = len({origin for _, _, _, origin in rows}) > 1
        raise SodLayoutError(
            f"{level.name}: configurations do not all carry the same number of "
            f"values ({detail}). PEAKS is a rectangular table -- one column per "
            "peak -- so this level cannot be converted. Within one level the "
            "composition is fixed, so unequal counts mean the inputs were not "
            "all produced by the same run."
            + (" The inputs here came from more than one file: a sparse "
               "ATOMDATA that labels only some of the target atoms cannot be "
               "mixed with a prediction that labels all of them."
               if mixed else "")
        )
    return counts.pop() if counts else 0


def prepare_level(level: Path, filenames, out_name: str,
                  force: bool) -> LevelConversion:
    """Read and validate one level, and decide what it needs.

    Nothing is written here.  Every level is prepared before any of them is
    written, so a collision or a ragged level on n12 cannot leave n00 to n11
    converted and the rest not: the run either does the whole project or
    changes nothing.  This is the same preflight the other tools do.

    An existing output is compared with the text this level would produce.
    Identical means the conversion has already been done and the file is left
    untouched; different means a real collision, and is refused without
    ``force``.  Existence alone is not the question -- answering it that way
    makes a pipeline that is re-run fail for having succeeded before.
    """
    if isinstance(filenames, str):
        filenames = (filenames,)
    rows = read_level(level, filenames)
    npeaks = check_rectangular(level, rows)
    if npeaks == 0:
        return LevelConversion(
            level=level,
            skipped=f"no values in any {' or '.join(filenames)} -- no target "
                    "atom at this composition, so no spectrum",
        )

    sources: dict[str, int] = {name: 0 for name in filenames}
    for _, _, _, origin in rows:
        sources[origin] += 1

    lines = []
    lowest = highest = None
    for _, _, values, _ in rows:
        ordered = [values[index] for index in sorted(values)]
        lowest = min(ordered) if lowest is None else min(lowest, *ordered)
        highest = max(ordered) if highest is None else max(highest, *ordered)
        lines.append(" ".join(format_value(value) for value in ordered))
    text = "\n".join(lines) + "\n"

    destination = level / out_name
    entry = LevelConversion(
        level=level, out=destination, configurations=len(lines), peaks=npeaks,
        lowest=lowest, highest=highest,
        sources={k: v for k, v in sources.items() if v},
    )
    if destination.exists() and not force:
        try:
            already = destination.read_text() == text
        except OSError:
            already = False
        if not already:
            raise SodLayoutError(
                f"{destination} already exists and is not what this run would "
                f"write.\n       Move it aside, or pass -force to overwrite it."
            )
        entry.up_to_date = True
        return entry
    entry.text = text
    return entry


def convert(root, levels=None, *, source: str | None = None,
            out: str = PEAKS_FILE, force: bool = False, say=print) -> Conversion:
    """Convert per-atom values into one ``PEAKS`` file per level.

    ``levels`` defaults to every ``nXX/`` in the project.  Returns a
    :class:`Conversion`; a level whose ``PEAKS`` is already exactly what this
    run would write is reported as up to date and left alone, and a level with
    no target atom at its composition has no spectrum and is skipped
    explicitly rather than given an empty file.
    """
    root = Path(root)
    levels = sodpaths.levels_of(root, levels)
    source = source or sodstructures.PREDICTIONS_FILE
    if isinstance(source, str):
        names = tuple(part.strip() for part in source.split(",") if part.strip())
    else:
        names = tuple(source)
    if not names:
        raise SodLayoutError("-file names no input file")
    if out in names:
        raise SodLayoutError(
            f"-out and -file are both {out!r}; the input would be overwritten"
        )
    if len(set(names)) != len(names):
        raise SodLayoutError(f"-file repeats a name: {', '.join(names)}")

    say(f"Converting {' then '.join(names)} to {out} in {len(levels)} "
        f"level(s) under {root}")

    conversion = Conversion(root=root, source=source, out=out, sources=names)
    for level in levels:
        conversion.levels.append(prepare_level(level, names, out, force))

    if not conversion.produced:
        raise SodLayoutError(
            f"no level produced a {out} file: no "
            f"{' or '.join(names)} anywhere holds a value"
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
        mix = ""
        if len(entry.sources) > 1:
            mix = (" -- "
                   + ", ".join(f"{count} from {name}"
                               for name, count in entry.sources.items()))
        say(
            f"  wrote {entry.level.name}/{out}: {entry.configurations} "
            f"configurations x {entry.peaks} peaks, values from "
            f"{entry.lowest:.6g} to {entry.highest:.6g}{mix}"
        )

    lowest, highest = conversion.span
    say(
        f"\n{len(conversion.written)} {out} file(s) written"
        + (f", {len(conversion.reused)} already up to date"
           if conversion.reused else "")
        + f"; values span {lowest:.6g} to {highest:.6g}."
    )
    return conversion


__all__ = [
    "Conversion", "LevelConversion", "convert", "prepare_level", "read_level",
    "check_rectangular", "format_value", "PEAKS_FILE",
]
