#!/usr/bin/env python3
"""The average structure of an ensemble, as a CIF: the command-line skin.

    sod_sod2cif.sh                          # every level, every temperature
    sod_sod2cif.sh -temperature 300         # one temperature
    sod_sod2cif.sh -temperature 300 1000 inf
    sod_sod2cif.sh -o average.cif           # one average, named
    sod_sod2cif.sh -geometry off            # occupancies only, parent geometry

There are exactly two places to run it, and each picks its ensemble from where
it stands.  In an ``nXX/`` level it averages the **canonical** ensemble at that
level's fixed composition, over the weights ``statsod`` wrote.  In a directory
holding an ``INGC`` it averages the **grand-canonical** ensemble at fixed
chemical potential, over every level in the ``INGC`` range and the weights
``gcstatsod`` wrote.  Anywhere else it stops and says so: a third mode that
corresponds to no ensemble would only be confusing.

Which of the two is decided by what is in the directory, not by its name --
``examples/example05/test_gcstat/`` is a grand-canonical directory that does
not look like ``x???``.

Temperatures are not free parameters here.  ``statsod`` evaluated the ones in
``TEMPERATURES`` and wrote them to ``probabilities.dat``, and this reads them;
asking for a temperature that is not there is answered by saying so, not by
interpolating something nothing computed.  With no ``-temperature`` it writes
one CIF per block in the file.

Relaxed geometry is averaged along with the occupancies when the
configurations have been relaxed -- the cell as a metric tensor, the
coordinates as displacements, both projected onto the parent's symmetry.  What
is available is decided by what the structure files hold, so this needs no
saying for the common cases and ``-geometry off`` turns it off entirely.

The workflow is :mod:`pysod.sod2cif`, which returns an ``Average`` and writes
nothing until asked, so a notebook can sweep temperature and plot a site
partition without producing files.

Needs only a standard Python 3.  A ``sod2cif_settings.yaml`` is read when one
exists -- and only then, so the PyYAML import never happens for a user who has
not written one.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from pysod import paths, settings, sod2cif
from pysod.ensemble import EnsembleError
from pysod.eqmatrix import EqmatrixError
from pysod.ingc import IngcError
from pysod.insod import InsodError
from pysod.probabilities import ProbabilitiesError
from pysod.sod2cif import Sod2cifError
from pysod.symmetry import SymmetryError

SETTINGS_FILE = "sod2cif_settings.yaml"

SCHEMA = {
    "output": {
        "occupancy-cutoff": ("occupancy_cutoff", float),
        "force": ("force", bool),
    },
    "ensemble": {
        "temperature": ("temperature", list),
    },
    "geometry": {
        "geometry": ("geometry", str),
        "relaxed": ("relaxed", str),
    },
}


def fail(message: str) -> None:
    print(f"Error: {message}", file=sys.stderr)
    raise SystemExit(1)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="sod_sod2cif.sh",
        allow_abbrev=False,
        description=(
            "Write the finite-temperature average structure of a SOD ensemble "
            "as a CIF with fractional occupancies, in the symmetry of the parent."
        ),
    )
    parser.add_argument(
        "-temperature", nargs="+", metavar="T",
        help="Temperatures in K, as written in probabilities.dat; 'inf' for the "
             "infinite-temperature limit. Default: every block in the file.")
    parser.add_argument(
        "-o", "-output", dest="output", metavar="PATH",
        help="Write to this file. Only valid when one level and one temperature "
             "are being written; otherwise the name is derived per average.")
    parser.add_argument(
        "-occupancy-cutoff", dest="occupancy_cutoff", type=float, default=0.0,
        metavar="X",
        help="Omit atom-site rows whose occupancy is below X. Normalisation and "
             "composition are checked before anything is omitted. Default: 0, "
             "write every row.")
    parser.add_argument(
        "-geometry", choices=("on", "off"), default="on",
        help="Average the relaxed cell and coordinates as well as the "
             "occupancies, when the configurations have been relaxed "
             "(default: on). How much can be averaged is decided by what the "
             "structure files hold: nothing when they were never relaxed, "
             "coordinates alone when the cell was held fixed, both when it was "
             "not. 'off' writes the occupancies over the parent's geometry.")
    parser.add_argument(
        "-relaxed", metavar="NAME",
        help="Per-configuration relaxed structure file to read, for the case "
             "where the default order -- relaxed.cif, relaxed_POSCAR, CONTCAR "
             "-- picks the wrong one.")
    parser.add_argument(
        "-force", action="store_true",
        help="Overwrite an existing output CIF.")
    parser.add_argument(
        "-settings", metavar="PATH",
        help=f"Settings file to read instead of {SETTINGS_FILE} beside INSOD.")
    parser.add_argument(
        "-q", "--quiet", action="store_true", dest="quiet",
        help="Print only warnings and errors.")
    return parser


def parse_temperature(token):
    """A temperature from the command line or from the settings file.

    The two arrive differently: argparse hands over strings, while YAML has
    already turned ``temperature: [300, 1000]`` into numbers.  Both are
    accepted, and ``inf`` in either spelling means the infinite-temperature
    limit.
    """
    if isinstance(token, bool):
        fail(f"{token!r} is not a temperature; give a number in K, or 'inf'.")
    if isinstance(token, (int, float)):
        import math

        # YAML's .inf, and a notebook's math.inf, mean the limit as much as the
        # word does.
        return None if math.isinf(float(token)) else float(token)
    if str(token).strip().lower() in ("inf", "infinite", "infinity"):
        return None
    try:
        return float(token)
    except (TypeError, ValueError):
        fail(f"{token!r} is not a temperature; give a number in K, or 'inf'.")


def output_name(level: str, temperature) -> str:
    if temperature is None:
        return "average_infT.cif"
    if float(temperature).is_integer():
        return f"average_{int(temperature)}K.cif"
    return f"average_{temperature:g}K.cif"


def report(result: sod2cif.Average, out: Path, quiet: bool) -> None:
    if quiet:
        return
    where = result.level
    if result.mode == "grand-canonical":
        span = f"{result.levels[0]}..{result.levels[-1]}" if result.levels else "?"
        print(f" > {where} at {result.label}, grand-canonical over {span}  ->  {out}")
        if result.chemical_potential is not None:
            print(f"     mu = {result.chemical_potential:.8f} eV, "
                  f"x = {result.composition:.8f}, "
                  f"<n> = {result.mean_level:.6f} substituents")
    else:
        print(f" > {where} at {result.label}  ->  {out}")
    print(f"     {result.configurations} inequivalent configurations, "
          f"{result.sum_degeneracies} in the full space ({result.ensemble_kind})")
    for entry in result.orbits:
        occupancies = "  ".join(
            f"{symbol} {value:.6f}" for symbol, value in entry.occupancies.items()
        )
        print(f"     {entry.parent_symbol} site {entry.parent_atom + 1} "
              f"({entry.sites} sites): {occupancies}   "
              f"{sod2cif.element_symbol(entry.remaining)} {entry.remaining_occupancy:.6f}")
    geometry = result.geometry
    if geometry is not None:
        print(f"     geometry: {sod2cif._geometry_summary(geometry)}")
        if geometry.cell is not None:
            a, b, c, alpha, beta, gamma = geometry.cell
            print(f"     averaged cell: a {a:.6f}  b {b:.6f}  c {c:.6f}  "
                  f"alpha {alpha:.4f}  beta {beta:.4f}  gamma {gamma:.4f}")
        for entry in geometry.sites:
            if entry.freedom == 0 and entry.projected_away > 1.0e-6:
                print(f"     site {entry.parent_atom + 1} cannot move: its site "
                      f"symmetry (order {entry.site_order}) allows no")
                print(f"           displacement, so the {entry.projected_away:.2e} "
                      "its configurations averaged to is what")
                print("           its own symmetry orbit cancels")
        for note in geometry.notes:
            print(f"     note: {note}")

    if not result.informative:
        print("     note: every target has one symmetry orbit, so these "
              "occupancies are")
        print("           the composition at any temperature. The "
              "*occupancies* are only")
        print("           informative when substituents can partition between "
              "orbits, or in")
        print("           the grand-canonical ensemble, where the composition "
              "floats.")
        if geometry is not None and geometry.case != "parent":
            # The cell and the spread are averages of calculated quantities, so
            # they say something the INSOD does not -- which is worth saying
            # here, because the sentence above used to be the last word and now
            # would read as though the whole file restated the composition.
            print("           The averaged geometry above is not in that "
                  "position: it is a")
            print("           property of the relaxations, not of the "
                  "composition.")


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    here = Path.cwd()
    try:
        mode = sod2cif.detect_mode(here)
    except Sod2cifError as exc:
        fail(str(exc))

    root = here.parent
    for name in ("INSOD", "SGO"):
        if not (root / name).is_file():
            fail(
                f"{root / name} not found. sod2cif is run from a directory "
                f"inside SODPROJECT -- an nXX/ level, or one holding an INGC -- "
                "and reads INSOD, SGO and EQMATRIX from the project above it."
            )

    settings_path = settings.find_file(root, args.settings, SETTINGS_FILE)
    if settings_path is None and args.settings is None:
        local = here / SETTINGS_FILE
        settings_path = local if local.is_file() else None
    if settings_path is not None:
        values = settings.load(settings_path, SCHEMA, {}, parser)
        for key, value in values.items():
            if getattr(args, key, None) in (None, False, 0.0):
                setattr(args, key, value)

    probabilities_path = here / "probabilities.dat"
    have_weights = probabilities_path.is_file()

    try:
        if args.temperature:
            temperatures = [parse_temperature(token) for token in args.temperature]
        elif have_weights:
            from pysod import probabilities as probabilities_mod
            temperatures = [block.temperature
                            for block in probabilities_mod.read(probabilities_path).blocks]
        else:
            # Nothing has been calculated here, which leaves exactly one
            # average defined: energies drop out as T -> infinity, so the
            # degeneracies are the whole answer. Do that rather than refuse.
            temperatures = [None]

        if not have_weights:
            which = "sod_gcstat.sh" if mode == "grand-canonical" else "sod_stat.sh"
            finite = [t for t in temperatures if t is not None]
            if mode == "grand-canonical":
                fail(
                    f"{probabilities_path} not found. sod2cif reads the ensemble "
                    f"weights the Fortran side computed rather than recomputing "
                    f"them; run {which} here first.\n"
                    "       There is no shortcut here. The degeneracies alone "
                    "give the canonical average\n"
                    "       at infinite temperature, but grand canonically at "
                    "fixed x the limit still\n"
                    "       needs a solve -- which is gcstatsod's job."
                )
            if finite:
                fail(
                    f"{probabilities_path} not found. sod2cif reads the ensemble "
                    f"weights the Fortran side computed rather than recomputing "
                    f"them; run {which} here first.\n"
                    "       The infinite-temperature average is the exception: "
                    "it weights by the degeneracies\n"
                    "       alone, so it needs no energies at all. Ask for it "
                    "with -temperature inf."
                )
            if not args.quiet:
                print(" > No probabilities.dat here, so averaging at infinite "
                      "temperature, where the")
                print("   degeneracies are the whole answer. Run sod_stat.sh "
                      "for any finite temperature.")

        if args.output and len(temperatures) > 1:
            fail(
                "-o names a single file, but this run would write "
                f"{len(temperatures)} temperatures. Narrow it with "
                "-temperature, or drop -o."
            )

        written = 0
        for temperature in temperatures:
            result = sod2cif.average(
                here, temperature, project_root=root,
                geometry=args.geometry != "off", relaxed=args.relaxed,
            )
            out = Path(args.output) if args.output else here / output_name(
                result.level, result.temperature)
            if out.exists() and not args.force:
                fail(f"{out} exists; use -force to overwrite it.")
            sod2cif.write(result, out, cutoff=args.occupancy_cutoff)
            for warning in result.warnings:
                print(f"Warning: {warning}", file=sys.stderr)
            report(result, out, args.quiet)
            written += 1
    except (Sod2cifError, EnsembleError, EqmatrixError, IngcError, InsodError,
            ProbabilitiesError, SymmetryError) as exc:
        fail(str(exc))

    if not args.quiet:
        print(f" > {written} CIF(s) written.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
