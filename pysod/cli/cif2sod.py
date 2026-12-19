#!/usr/bin/env python3
"""Turn a disordered CIF into a SOD project: the command-line skin.

    sod_cif2sod.sh disordered.cif -supercell 2 2 2
    sod_cif2sod.sh disordered.cif -supercell 2 2 2 -out SODPROJECT -filer 0
    sod_cif2sod.sh disordered.cif -supercell 3 1 1 -nearestx

Writes ``INSOD`` and ``SGO`` and stops there, because that is the point at which
the user should read what was inferred before spending anything.  ``sod_comb.sh``
is the next step and is printed as such.

The one decision this makes on the user's behalf that is not simply
transcription is which occupant substitutes: by default the minority one, into
the majority's lattice, which is how the same problem is written in every
committed example.  ``-substitute`` reverses it, and for a partially occupied
site ``-substitute <element>`` builds the example07 arrangement instead --
atoms substituted into an empty sublattice.

Everything else that could surprise is reported rather than assumed.  A
composition the supercell cannot express stops the run and names the supercells
that could; ``-nearestx`` downgrades that to a warning and takes the nearest
count.  The workflow itself is :mod:`pysod.cif2sod`, which returns a
``Conversion`` and writes nothing until asked.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from pysod import cif2sod
from pysod.cif import CifError
from pysod.cif2sod import Cif2SodError
from pysod.insod import FILER_CHOICES, InsodError
from pysod.symmetry import SymmetryError


def fail(message: str) -> None:
    print(f"Error: {message}", file=sys.stderr)
    raise SystemExit(1)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="sod_cif2sod.sh",
        allow_abbrev=False,
        description=(
            "Write the INSOD and SGO for a CIF with substitutional disorder, "
            "in a supercell of your choosing."
        ),
    )
    parser.add_argument("cif", help="CIF file with partially occupied sites.")
    parser.add_argument(
        "-supercell", nargs=3, type=int, required=True, metavar=("NA", "NB", "NC"),
        help="Supercell multipliers along a, b and c.")
    parser.add_argument(
        "-out", default=".", metavar="DIR",
        help="Directory to write INSOD and SGO into (default: the current one).")
    parser.add_argument(
        "-substitute", metavar="SYMBOL",
        help="Which occupant of the disordered site is the substituted species: "
             "an element symbol, or 'vacancy'. Default: the minority occupant.")
    parser.add_argument(
        "-primitive", action="store_true",
        help="Reduce a centred cell to its primitive cell first, so -supercell "
             "multiplies the primitive cell. For an F-centred lattice this is "
             "four times fewer atoms for the same multipliers.")
    parser.add_argument(
        "-range", action="store_true", dest="range_",
        help="Write nsubs as 0:N instead of N, so sod_comb.sh enumerates every "
             "level up to the target. Far cheaper for a large target: combsod "
             "builds each level recursively from the one below rather than "
             "enumerating C(sites, N) directly.")
    parser.add_argument(
        "-nearestx", action="store_true",
        help="Accept the nearest composition this supercell can express, instead "
             "of stopping when it cannot match the CIF's exactly.")
    parser.add_argument(
        "-filer", type=int, default=-1, metavar="N",
        help="Calculator input files for sod_gener.sh to write: "
             + ", ".join(f"{key} {name}" for key, name in sorted(FILER_CHOICES.items()))
             + " (default: -1).")
    parser.add_argument(
        "-title", metavar="TEXT", help="Title line for the INSOD.")
    parser.add_argument(
        "-sgo", metavar="FILE",
        help="Use this operator file instead of the CIF's own symmetry list.")
    parser.add_argument(
        "-block", metavar="NAME",
        help="Data block to read, for a CIF holding more than one "
             "(default: the first).")
    parser.add_argument(
        "-force", action="store_true",
        help="Overwrite an existing INSOD or SGO.")
    parser.add_argument(
        "-q", action="store_true", help="Only report errors.")
    return parser


def report(conversion: cif2sod.Conversion, say) -> None:
    """What was read, what was inferred, and what it means for the enumeration."""
    composition = conversion.composition
    built = conversion.insod
    na, nb, nc = built.supercell
    substituted = composition.substituent_label()
    remaining = composition.remaining_label()
    nsubs = built.nsubs[0][0]
    written = f"0 to {conversion.insod_nsubs}" if isinstance(nsubs, str) else str(nsubs)

    say(f"  parent structure : {len(built.symbols)} species "
        f"({' '.join(built.symbols)}), {len(built.coords)} sites in the "
        f"asymmetric unit")
    say(f"  symmetry         : {conversion.sgo_source}")
    say(f"  disordered site  : {substituted} / {remaining}, "
        f"x({substituted}) = {composition.x_exact} "
        f"({float(composition.x_exact):.6g})")
    say(f"  supercell        : {na}x{nb}x{nc}, {conversion.target_sites} target sites")
    say(f"  substitutions    : {written} of {conversion.target_sites} "
        f"-> x = {conversion.x_achieved} ({float(conversion.x_achieved):.6g})"
        + ("" if conversion.exact else "   [nearest, not exact]"))


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    say = (lambda *_: None) if args.q else (lambda text="": print(text))

    source = Path(args.cif)
    if not source.is_file():
        fail(f"CIF file not found: {source}")
    if any(value < 1 for value in args.supercell):
        fail(f"supercell multipliers must be 1 or more: "
             f"{' '.join(str(value) for value in args.supercell)}")

    try:
        conversion = cif2sod.convert(
            source,
            tuple(args.supercell),
            block=args.block,
            substitute=args.substitute,
            nearest_x=args.nearestx,
            filer=args.filer,
            title=args.title,
            sgo_path=args.sgo,
            primitive=args.primitive,
            levels=args.range_,
        )
    except (Cif2SodError, CifError, InsodError, SymmetryError) as exc:
        fail(str(exc))
    except OSError as exc:
        fail(str(exc))

    say(f"Reading {source}")
    report(conversion, say)

    # Notes and warnings go to stderr, and survive -q. They are the caveats a
    # generated INSOD carries -- a composition that is only the nearest one, a
    # placeholder species, an operator file guessed from a space group number --
    # and a user who silenced the progress output still has to see them.
    for note in conversion.notes:
        print(f"\nNote: {note}", file=sys.stderr)
    for warning in conversion.warnings:
        print(f"\nWarning: {warning}", file=sys.stderr)

    try:
        written = conversion.write(args.out, force=args.force)
    except (Cif2SodError, OSError) as exc:
        fail(str(exc))

    say("")
    for path in written:
        say(f"  wrote {path}")
    say(
        "\nRead the INSOD before running anything -- the substitution count is "
        "the part worth checking. Then:"
        f"\n    cd {args.out}"
        "\n    sod_comb.sh        # enumerate the inequivalent configurations"
        + ("\n    sod_gener.sh       # write the calculator input files"
           if conversion.insod.filer >= 0 else
           "\n                       # (FILER is -1: set it to write calculator "
           "input files)")
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
