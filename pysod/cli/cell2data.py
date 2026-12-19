#!/usr/bin/env python3
"""Relaxed cell parameters into the ``DATA`` file ``statsod`` averages.

The command-line skin over :func:`pysod.cell2data.convert`: argparse and
printing.  The conversion itself is importable and returns a ``Conversion``, so
a notebook can run this step without synthesising an ``argv``.

    sod_cell2data.sh                   # every nXX/, CELL -> DATA
    sod_cell2data.sh -lattice cub      # and check the column count

Like the other post-processing tools it runs from SODPROJECT/ (every nXX/) or
from SODPROJECT/nXX/ (that level only).  Nothing here imports ase, numpy or
torch: it is text in, text out, and runs under any Python 3.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pysod.paths as sodpaths
from pysod.cell import LATTICE_SYSTEMS, CellFileError
from pysod.cell2data import CELL_FILE, DATA_FILE
from pysod.paths import SodLayoutError


def fail(message: str) -> None:
    print(f"Error: {message}", file=sys.stderr)
    raise SystemExit(1)


def resolve_levels(level_arg: str | None) -> tuple[Path, list[Path]]:
    """SODPROJECT root and the levels to process, as the other tools resolve them."""
    root = sodpaths.find_project_root(Path.cwd())
    if level_arg:
        candidate = Path(level_arg)
        level = candidate if candidate.is_absolute() else root / candidate
        if not level.is_dir():
            raise SodLayoutError(f"level directory not found: {level}")
        return root, [level]
    enclosing = sodpaths.find_level_name(root, Path.cwd())
    if enclosing:
        return root, [root / enclosing]
    levels = sodpaths.level_dirs(root)
    if not levels:
        raise SodLayoutError(f"no nXX/ folders found in {root}")
    return root, levels


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="sod_cell2data.sh",
        allow_abbrev=False,
        description=(
            "Convert each level's CELL file of relaxed cell parameters into "
            "the DATA file that sod_stat.sh averages over the ensemble."
        ),
    )
    parser.add_argument(
        "-lattice", metavar="SYS", choices=LATTICE_SYSTEMS,
        help="Lattice system the CELL was written for (%(choices)s). Optional: "
             "CELL does not record it, so this only checks that the number of "
             "columns is the one that system has.")
    parser.add_argument(
        "-file", default=CELL_FILE, metavar="NAME",
        help=f"Per-level input filename (default: {CELL_FILE}).")
    parser.add_argument(
        "-out", default=DATA_FILE, metavar="NAME",
        help=f"Per-level output filename (default: {DATA_FILE}).")
    parser.add_argument(
        "-level", metavar="nXX",
        help="Convert this level only, from anywhere in the project.")
    parser.add_argument(
        "-force", action="store_true",
        help="Overwrite an existing output file that differs from this run's.")
    parser.add_argument(
        "-q", action="store_true", help="Only report errors.")
    return parser


def main(argv: list[str] | None = None) -> int:
    from pysod import cell2data

    args = build_parser().parse_args(argv)
    say = (lambda *_: None) if args.q else (lambda text: print(text))

    try:
        root, levels = resolve_levels(args.level)
        cell2data.convert(
            root, levels, source=args.file, out=args.out,
            lattice=args.lattice, force=args.force, say=say,
        )
    except (SodLayoutError, CellFileError) as exc:
        fail(str(exc))

    # What to do with the DATA files is the next step rather than part of the
    # conversion, so it is printed here and not by the workflow.
    say(
        f"Averaging the {args.out} columns over the ensemble is sod_stat.sh's "
        "job:"
        "\n    sod_stat.sh     # writes nXX/ave_data.dat, one row per temperature"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
