#!/usr/bin/env python3
"""Per-atom values into the peak list ``peaks2spec`` broadens.

The command-line skin over :func:`pysod.atomdata2peaks.convert`: argparse and
printing.  The conversion itself is importable and returns a ``Conversion``, so
a notebook can run this step without synthesising an ``argv``.

    sod_atomdata2peaks.sh                  # every nXX/, ATOMDATA_PRED -> PEAKS
    sod_atomdata2peaks.sh -file ATOMDATA   # convert DFT labels instead
    sod_atomdata2peaks.sh -file ATOMDATA,ATOMDATA_PRED   # DFT where it exists

Like the other post-processing tools it runs from SODPROJECT/ (every nXX/) or
from SODPROJECT/nXX/ (that level only).  Nothing here imports ase, numpy or
torch: it is text in, text out, and runs under any Python 3.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pysod.paths as sodpaths
import pysod.structures as sodstructures
from pysod.atomdata2peaks import PEAKS_FILE
from pysod.paths import SodLayoutError
from pysod.structures import TrainLocalError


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
        prog="sod_atomdata2peaks.sh",
        allow_abbrev=False,
        description=(
            "Convert per-atom ATOMDATA/ATOMDATA_PRED values into the "
            "per-configuration PEAKS file that sod_p2s.sh broadens into spectra."
        ),
    )
    parser.add_argument(
        "-file", default=sodstructures.PREDICTIONS_FILE, metavar="NAME[,NAME...]",
        help="Per-configuration input filename, or several in preference "
             "order: each configuration contributes the first of them it has "
             f"(default: {sodstructures.PREDICTIONS_FILE}; use ATOMDATA to "
             "convert DFT labels instead, or "
             f"ATOMDATA,{sodstructures.PREDICTIONS_FILE} to take the "
             "calculated value wherever it exists and the prediction "
             "elsewhere).")
    parser.add_argument(
        "-out", default=PEAKS_FILE, metavar="NAME",
        help=f"Per-level output filename (default: {PEAKS_FILE}).")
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
    from pysod import atomdata2peaks

    args = build_parser().parse_args(argv)
    say = (lambda *_: None) if args.q else (lambda text: print(text))

    try:
        root, levels = resolve_levels(args.level)
        atomdata2peaks.convert(
            root, levels, source=args.file, out=args.out, force=args.force,
            say=say,
        )
    except (SodLayoutError, TrainLocalError) as exc:
        fail(str(exc))

    # What to do with the PEAKS files is the next step rather than part of the
    # conversion, so it is printed here and not by the workflow.
    say(
        f"Each level now needs an INP2S beside its {args.out} -- see README.md, "
        "'Averaging spectra' -- and then:"
        "\n    sod_p2s.sh      # in each nXX/, writes SPECTRA and XSPEC"
        "\n    sod_stat.sh     # ensemble-averages them into ave_spectra.dat"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
