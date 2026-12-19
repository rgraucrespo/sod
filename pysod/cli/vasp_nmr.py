#!/usr/bin/env python3
"""VASP NMR shieldings into the per-atom ATOMDATA the surrogate learns from.

    sod_vasp_nmr.sh -element Li -reference 90.9856

Reads each configuration's ``OUTCAR`` from a ``LCHIMAG = .TRUE.`` run and writes
``cYY/ATOMDATA``: one line per atom of the chosen element, ``index  shift``, with
``shift = reference - sigma_iso`` in ppm.  That is the file
``sod_mace_trainlocal.sh`` trains on, and from there the chain to a spectrum is
the existing one:

    sod_vasp_nmr.sh          -> cYY/ATOMDATA         (the DFT labels)
    sod_mace_trainlocal.sh   -> cYY/ATOMDATA_PRED    (the rest of the ensemble)
    sod_atomdata2peaks.sh    -> nXX/PEAKS
    sod_p2s.sh               -> SPECTRA, XSPEC
    sod_stat.sh              -> ave_spectra.dat

``-reference`` is the isotropic shielding of your standard, computed with the
same PAW datasets, cutoff and ``LCHIMAG`` settings -- a shift is a difference of
two shieldings and only means anything when both come from the same setup.  Run
the reference compound yourself and read its value with ``-show``.

Like the other post-processing scripts it runs from SODPROJECT/ (every nXX/) or
from SODPROJECT/nXX/ (that level only).  Only configurations that actually have
an OUTCAR are written, because NMR labels are deliberately sparse -- that is the
premise of the surrogate.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pysod.paths as sodpaths
from pysod.calculators import vasp
from pysod.calculators.vasp import VaspError
from pysod.paths import SodLayoutError


def fail(message: str) -> None:
    print(f"Error: {message}", file=sys.stderr)
    raise SystemExit(1)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="sod_vasp_nmr.sh",
        allow_abbrev=False,
        description="Turn VASP NMR chemical shieldings into per-atom ATOMDATA.",
    )
    parser.add_argument(
        "-element", metavar="SYMBOL",
        help="Element whose shifts to write, e.g. Li.")
    parser.add_argument(
        "-reference", type=float, metavar="PPM",
        help="Isotropic shielding of the reference compound, same settings. "
             "shift = reference - sigma.")
    parser.add_argument(
        "-show", metavar="OUTCAR", nargs="?", const="OUTCAR",
        help="Print the shieldings in one OUTCAR and stop. Use this on the "
             "reference compound to get the number for -reference.")
    parser.add_argument(
        "-outcar", default="OUTCAR", metavar="NAME",
        help="NMR output filename in each cYY/ (default: OUTCAR).")
    parser.add_argument(
        "-poscar", default="POSCAR", metavar="NAME",
        help="The VASP input geometry in each cYY/, used to map ion order onto "
             "structure order (default: POSCAR).")
    parser.add_argument(
        "-structure", default="configuration.cif", metavar="NAME",
        help="Structure whose atom order the ATOMDATA indices refer to "
             "(default: configuration.cif).")
    parser.add_argument(
        "-out", default="ATOMDATA", metavar="NAME",
        help="Output filename in each cYY/ (default: ATOMDATA).")
    parser.add_argument(
        "-nog0", action="store_true",
        help="Use the shielding excluding the G=0 term. Must match how the "
             "reference was read.")
    parser.add_argument(
        "-level", metavar="nXX", help="This level only.")
    parser.add_argument(
        "-force", action="store_true", help="Overwrite existing files.")
    parser.add_argument("-q", action="store_true", help="Only report errors.")
    return parser


def show(path: str, include_g0: bool) -> int:
    try:
        found = vasp.read_shieldings(path)
        cell = vasp.read_poscar(Path(path).parent / "POSCAR")
    except VaspError as exc:
        fail(str(exc))
    print(f"{path}: {len(found)} ions")
    print(f"{'ion':>5}  {'element':>7}  {'sigma_iso':>12}  {'span':>9}  {'skew':>8}")
    for index, shielding in enumerate(found):
        symbol = cell.symbols[index] if index < len(cell.symbols) else "?"
        print(f"{index + 1:>5}  {symbol:>7}  "
              f"{shielding.value(include_g0):>12.4f}  "
              f"{shielding.span:>9.4f}  {shielding.skew:>8.4f}")
    print(
        "\nsigma_iso is "
        + ("including" if include_g0 else "excluding")
        + " the G=0 term. Pass one of these as -reference, and keep the same "
          "choice for the configurations."
    )
    return 0


def resolve_levels(level_arg: str | None):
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


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    include_g0 = not args.nog0

    if args.show:
        return show(args.show, include_g0)
    if not args.element or args.reference is None:
        fail("-element and -reference are both required "
             "(use -show OUTCAR on the reference compound to get the number)")

    say = (lambda *_: None) if args.q else (lambda text="": print(text))
    try:
        root, levels = resolve_levels(args.level)
    except SodLayoutError as exc:
        fail(str(exc))

    say(f"Reading {args.outcar} in {len(levels)} level(s) under {root}")
    say(f"  shift = {args.reference} - sigma_iso "
        f"({'including' if include_g0 else 'excluding'} G=0), element {args.element}")

    # Everything is read and validated before anything is written, so a bad
    # OUTCAR half way through cannot leave a level partly labelled.
    prepared, skipped = [], 0
    for level in levels:
        for _, directory in sodpaths.config_dirs(level):
            outcar = directory / args.outcar
            if not outcar.is_file():
                skipped += 1
                continue
            destination = directory / args.out
            if destination.exists() and not args.force:
                fail(f"{destination} already exists. Pass -force to overwrite it.")
            try:
                values = vasp.shifts(
                    outcar, directory / args.poscar, directory / args.structure,
                    element=args.element, reference=args.reference,
                    include_g0=include_g0,
                )
            except VaspError as exc:
                fail(f"{level.name}/{directory.name}: {exc}")
            if not values:
                fail(f"{level.name}/{directory.name}: no {args.element} atoms")
            prepared.append((level, directory, destination, values))

    if not prepared:
        fail(f"no configuration has a {args.outcar}; nothing to convert")

    lowest = min(min(v.values()) for _, _, _, v in prepared)
    highest = max(max(v.values()) for _, _, _, v in prepared)
    for level, directory, destination, values in prepared:
        destination.write_text(vasp.format_atomdata(values, [
            f"property: {args.element} isotropic chemical shift (ppm)",
            f"source: {args.outcar} via sod_vasp_nmr.sh",
            f"shift = {args.reference} - sigma_iso "
            f"({'including' if include_g0 else 'excluding'} G=0)",
            f"indices refer to the atom order of {args.structure}",
        ]))
        say(f"  wrote {level.name}/{directory.name}/{args.out}: "
            f"{len(values)} {args.element} atoms")

    say("")
    say(f"{len(prepared)} configuration(s) labelled, {skipped} with no "
        f"{args.outcar} left alone.")
    say(f"Shifts span {lowest:.4f} to {highest:.4f} ppm.")
    say("\nNext: sod_mace_trainlocal.sh train -elements " + args.element)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
