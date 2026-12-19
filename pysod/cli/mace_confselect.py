#!/usr/bin/env python3
"""Choose which SOD configurations are worth calculating.

The command-line skin over :func:`pysod.mace.confselect.select`: argparse, the
settings file, and printing.  The workflow itself is importable and returns a
``Selection``, so a notebook calls it directly rather than synthesising an
``argv``.

    cd SODPROJECT
    sod_mace_confselect.sh -fraction 0.10 -elements Sn
    sod_mace_confselect.sh -n 200 -strategy coverage        # every atom counts

Options may also be set in a mace_confselect_settings.yaml file in SODPROJECT;
anything on the command line wins.  The budget may live in either place, but
exactly one of -n or -fraction has to be set somewhere.

It writes a list of chosen configurations and a manifest, and prints the
sod_gener.sh -choose command that generates exactly those directories.  It never
writes into the configuration directories themselves.

Run it with an interpreter that has torch, ase and mace-torch; see pysod/README.md.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pysod.paths as sodpaths
from pysod.paths import SodLayoutError

SELECTION_FILE = "CONFSELECT"
SETTINGS_FILE = "mace_confselect_settings.yaml"

# The file is grouped by topic and the command line is flat; this maps one onto
# the other and is also what validates the file. The budget can live here too,
# so a project that always selects the same share needs no arguments at all.
SCHEMA: dict[str, dict[str, tuple[str, type]]] = {
    "data": {
        "structure": ("structure", str),
        "format": ("format", str),
        "elements": ("elements", str),
    },
    "foundation": {
        "model": ("model", str),
        "checkpoint": ("checkpoint", str),
        "device": ("device", str),
    },
    "selection": {
        "strategy": ("strategy", str),
        "n": ("n", int),
        "fraction": ("fraction", float),
        "coverage": ("coverage", float),
        "curve": ("curve", str),
        "include": ("include", str),
        "seed": ("seed", int),
    },
    "output": {
        "selection": ("out", str),
        "cache": ("cache", str),
        "overwrite": ("force", bool),
    },
}

DEFAULTS: dict[str, object] = {
    "structure": None, "format": None, "elements": None,
    "model": "medium-0b2", "checkpoint": None, "device": "auto",
    "strategy": "coverage", "n": None, "fraction": None, "include": None,
    "coverage": None, "curve": None,
    "seed": 42, "out": SELECTION_FILE, "cache": None, "force": False,
    "include_file": None, "q": False,
}

CHOICES: dict[str, tuple[str, ...]] = {
    "device": ("auto", "cuda", "cpu"),
    "format": ("cif", "vasp"),
}


def fail(message: str) -> None:
    print(f"Error: {message}", file=sys.stderr)
    raise SystemExit(1)


def build_parser() -> argparse.ArgumentParser:
    import pysod.mace.selection as selection

    parser = argparse.ArgumentParser(
        prog="sod_mace_confselect.sh",
        allow_abbrev=False,
        description="Choose which configurations to calculate, by covering the "
        "atomic environments the ensemble contains. Property-agnostic: the same "
        "selection serves NMR shifts, binding energies, or energies and forces "
        "for fine-tuning.",
    )
    add = parser.add_argument
    S = argparse.SUPPRESS
    add("level", nargs="?", default=S,
        help="Level directory (e.g. n04). Default: inferred from the working directory.")
    size = parser.add_mutually_exclusive_group()
    size.add_argument("-n", type=int, default=S,
                      help="How many configurations to choose.")
    size.add_argument("-fraction", type=float, default=S,
                      help="Choose this fraction of the candidates, e.g. 0.10.")
    add("-coverage", type=float, default=S, metavar="FRACTION",
        help="Stop once this fraction of achievable coverage is reached, "
             "instead of spending the whole budget. -n (or -fraction) then acts "
             "as a cap: whichever comes first. Coverage strategy only.")
    add("-curve", default=S, metavar="FILE",
        help="Write the coverage-against-budget curve here, one "
             "'count coverage' row per pick.")
    add("-strategy", choices=list(selection.STRATEGIES), default=S,
        help=f"(default: {selection.DEFAULT_STRATEGY})")
    add("-settings", default=S, metavar="FILE",
        help=f"Settings file (default: SODPROJECT/{SETTINGS_FILE} if present).")
    add("-include", default=S, metavar="LIST",
        help="Configurations that must be selected whatever the strategy chooses, "
             "comma-separated. Accepts a level name (n04), a configuration "
             "(n04/c07), or the word 'endmembers' for the lowest and highest "
             "compositions. Composes with any strategy.")
    add("-include-file", default=S, metavar="FILE", dest="include_file",
        help="The same, one entry per line; '#' comments ignored. A previous "
             "CONFSELECT can be fed straight back in.")
    add("-elements", default=S, metavar="LIST", nargs="+",
        help="Elements whose environments must be covered, separated by commas "
             "or spaces. 'all' (the default) covers every atom, which is what "
             "fine-tuning on energies and forces wants; name an element for a "
             "site-resolved property of that element.")
    add("-structure", default=S,
        help="Structure filename in each cYY/ (default: from the INSOD FILER value).")
    add("-format", choices=("cif", "vasp"), default=S,
        help="Structure format, when the filename does not say.")
    add("-model", default=S, help="MACE foundation model (default: medium-0b2).")
    add("-checkpoint", default=S, help="Local MACE checkpoint (overrides -model).")
    add("-device", choices=("auto", "cuda", "cpu"), default=S, help="(default: auto)")
    add("-seed", type=int, default=S, help="(default: 42)")
    add("-out", default=S, metavar="FILE",
        help=f"Where to write the chosen configurations (default: {SELECTION_FILE}).")
    add("-cache", default=S, metavar="FILE",
        help="Cache the descriptors here, so a rerun at another budget is instant.")
    add("-force", action="store_true", default=S,
        help="Redo the selection, replacing an existing selection file.")
    add("-q", action="store_true", default=S, help="Suppress progress output.")
    return parser


def resolve_levels(root: Path, level_arg: str | None):
    """The same invocation modes as every other post-processing script."""
    if level_arg:
        candidate = Path(level_arg)
        level = candidate if candidate.is_absolute() else root / candidate
        if not level.is_dir():
            raise SodLayoutError(f"level directory not found: {level}")
        return [level]
    enclosing = sodpaths.find_level_name(root, Path.cwd())
    if enclosing:
        return [root / enclosing]
    levels = sodpaths.level_dirs(root)
    if not levels:
        raise SodLayoutError(f"no nXX/ folders found in {root}")
    return levels


def check_budget(args, parser: argparse.ArgumentParser, settings_path) -> None:
    """A budget is not optional, but it may come from either place."""
    if args.n is not None and args.fraction is not None:
        parser.error(
            f"{settings_path} sets both n and fraction under 'selection'; "
            "they are two ways of saying the same thing, so set one"
        )
    if args.coverage is not None and not 0 < args.coverage <= 1:
        parser.error("-coverage must be greater than 0 and at most 1")
    if args.n is None and args.fraction is None:
        parser.error(
            "give exactly one of -n or -fraction, on the command line or under "
            f"'selection' in {SETTINGS_FILE}"
        )
    if args.n is not None and args.n < 1:
        parser.error("-n must be at least 1")
    if args.fraction is not None and not 0 < args.fraction <= 1:
        parser.error("-fraction must be greater than 0 and at most 1")


def report_next_steps(selection, levels, say) -> None:
    """The -choose commands that generate exactly this selection.

    The point of a selection is what you run next, so this is printed whether
    one level was processed or several: genersod chooses within one level, so a
    multi-level selection is one command per level, each run from that level.
    """
    by_level = selection.indices_by_level()
    say("")
    say("To generate just these, from SODPROJECT:")
    if len(by_level) == 1 and len(levels) == 1:
        indices = " ".join(str(index) for index in next(iter(by_level.values())))
        say(f"  sod_gener.sh -choose {indices}")
    else:
        for level, values in by_level.items():
            indices = " ".join(str(index) for index in values)
            say(f"  (cd {level} && sod_gener.sh -choose {indices})")
    say("")
    say("Then calculate them, and fine-tune a potential on the result:")
    say("  sod_mace_finetune.sh scan")


def main(argv: list[str] | None = None) -> int:
    import pysod.settings as sodsettings

    parser = build_parser()
    given = vars(parser.parse_args(argv))
    level_arg = given.pop("level", None)
    explicit_settings = given.pop("settings", None)

    try:
        root = sodpaths.find_project_root(Path.cwd())
        levels = resolve_levels(root, level_arg)
        settings_path = sodsettings.find_file(root, explicit_settings, SETTINGS_FILE)
    except (SodLayoutError, FileNotFoundError) as exc:
        fail(str(exc))

    from_file = sodsettings.load(settings_path, SCHEMA, CHOICES, parser) if settings_path else {}
    # -n and -fraction are two ways of saying the same thing, so one given on the
    # command line replaces the other from the file rather than colliding with
    # it. Without this, `-n 12` against a file holding `fraction: 0.10` looks
    # like both were set and is rejected.
    if "n" in given:
        from_file.pop("fraction", None)
    if "fraction" in given:
        from_file.pop("n", None)
    args = argparse.Namespace(**{**DEFAULTS, **from_file, **given})
    say = (lambda *_: None) if args.q else (lambda message: print(message))
    if settings_path:
        overridden = sorted(set(from_file) & set(given))
        note = f" (overridden on the command line: {', '.join(overridden)})" if overridden else ""
        say(f"Settings: {settings_path}{note}")

    check_budget(args, parser, settings_path)

    try:
        import numpy  # noqa: F401

        from pysod.mace import confselect
    except ImportError as exc:
        fail(
            f"the MACE stack is not available in this interpreter ({sys.executable}).\n"
            f"       {exc}\n"
            "       Install torch, ase, mace-torch and numpy (see pysod/README.md)."
        )

    from pysod.structures import TrainLocalError

    try:
        selection = confselect.select(
            root, levels, n=args.n, fraction=args.fraction,
            strategy=args.strategy, seed=args.seed, include=args.include,
            include_file=args.include_file, elements=args.elements,
            structure=args.structure, structure_format=args.format,
            coverage=args.coverage, curve=args.curve, out=args.out,
            cache=args.cache, model=args.model, checkpoint=args.checkpoint,
            device=args.device, force=args.force, say=say,
        )
    except (SodLayoutError, TrainLocalError, ValueError) as exc:
        fail(str(exc))

    report_next_steps(selection, levels, say)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
