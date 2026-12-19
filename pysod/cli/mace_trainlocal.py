#!/usr/bin/env python3
"""Learn a per-atom property from sparse DFT labels, using frozen MACE descriptors.

The command-line skin over :mod:`pysod.mace.trainlocal`: argparse, the settings
file, and printing.  The workflow itself is importable and returns objects, so a
notebook calls ``trainlocal.train(...)`` directly rather than synthesising an
``argv``.

Like the other post-processing tools it runs from SODPROJECT/ (every nXX/), from
SODPROJECT/nXX/ (that level only), or on a named level.  A root-level training
run pools labels across levels into one readout per element; it does not fit an
independent readout per folder.

    sod_mace_trainlocal.sh train   -out runs/sn_shift
    sod_mace_trainlocal.sh predict -trained runs/sn_shift/model -out runs/sn_pred

Run it with an interpreter that has torch, ase and mace-torch; see pysod/README.md.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pysod.paths as sodpaths
from pysod.paths import SodLayoutError

SETTINGS_FILE = "mace_trainlocal_settings.yaml"


# ── settings ──────────────────────────────────────────────────────────────────
#
# The settings file is nested by topic; the command line is flat.  SCHEMA maps
# one onto the other, and is also what validates the file: a section or key that
# is not here is an error, not a silently ignored line.

SCHEMA: dict[str, dict[str, tuple[str, type]]] = {
    "property": {
        "name": ("property", str),
        "units": ("units", str),
        "reference": ("reference", str),
    },
    "data": {
        "structure": ("structure", str),
        "format": ("format", str),
        "labels": ("labels", str),
        "elements": ("elements", list),
    },
    "foundation": {
        "model": ("model", str),
        "checkpoint": ("checkpoint", str),
        "device": ("device", str),
    },
    "readout": {
        "type": ("readout", str),
    },
    "ridge": {
        "alpha_grid": ("alphagrid", list),
        "fixed_alpha": ("alpha", float),
    },
    "validation": {
        "group_by": ("groupby", str),
        "outer_folds": ("outerfolds", int),
        "inner_folds": ("innerfolds", int),
        "seed": ("seed", int),
    },
    "output": {
        "predict_all": ("predictall", bool),
        "atom_predictions": ("predictions", str),
        "overwrite": ("force", bool),
    },
}

DEFAULTS: dict[str, object] = {
    "property": "property",
    "units": "",
    "reference": "",
    "structure": None,
    "format": None,
    "labels": "ATOMDATA",
    "elements": None,
    "model": "medium-0b2",
    "checkpoint": None,
    "device": "auto",
    "readout": "ridge",
    "alphagrid": None,
    "alpha": 1.0,
    "groupby": "configuration",
    "outerfolds": 5,
    "innerfolds": 3,
    "seed": 42,
    "predictall": True,
    "predictions": "ATOMDATA_PRED",
    "force": False,
    "embedcheckpoint": False,
    "skipmissing": False,
    "q": False,
}

CHOICES: dict[str, tuple[str, ...]] = {
    "device": ("auto", "cuda", "cpu"),
    "format": ("cif", "vasp"),
    "readout": ("ridge",),
    "groupby": ("configuration", "composition"),
}


def fail(message: str) -> None:
    print(f"Error: {message}", file=sys.stderr)
    raise SystemExit(1)


def load_settings(path: Path, parser: argparse.ArgumentParser) -> dict[str, object]:
    """Read and validate the nested settings file into flat option names."""
    import pysod.settings as sodsettings

    return sodsettings.load(path, SCHEMA, CHOICES, parser)


def find_settings_file(root: Path, explicit: str | None) -> Path | None:
    """Explicit path wins; otherwise SODPROJECT only.

    Deliberately narrower than mace/run.py's nXX-then-root lookup.  A
    pooled multi-level run has to resolve one property, one unit convention and
    one foundation model, so per-level files are not consulted -- combining
    incompatible ones silently is exactly the failure to avoid.
    """
    import pysod.settings as sodsettings

    try:
        return sodsettings.find_file(root, explicit, SETTINGS_FILE)
    except FileNotFoundError as exc:
        raise SodLayoutError(str(exc)) from None


def check_no_level_settings(levels: list[Path]) -> None:
    stray = [level / SETTINGS_FILE for level in levels if (level / SETTINGS_FILE).is_file()]
    if stray:
        fail(
            f"per-level settings found: {', '.join(str(path) for path in stray)}.\n"
            f"       A training run resolves one property and one foundation "
            f"model for all levels,\n"
            f"       so {SETTINGS_FILE} is read from SODPROJECT only. "
            f"Use -settings PATH to choose one."
        )


def resolved_settings_yaml(settings: dict) -> str:
    """The effective settings, in the file's own nested shape."""
    import pysod.settings as sodsettings

    return sodsettings.render(
        SCHEMA, settings,
        "resolved_settings.yaml -- the settings this run actually used,\n"
        "after defaults, the settings file and the command line.",
    )


# ── command line ──────────────────────────────────────────────────────────────


def add_common(add) -> None:
    S = argparse.SUPPRESS
    add("level", nargs="?", default=S,
        help="Level directory (e.g. n04). Default: inferred from the working directory.")
    add("-out", default=S, required=True, metavar="DIR",
        help="Run directory for the model and reports.")
    add("-structure", default=S,
        help="Structure filename in each cYY/ (default: from the INSOD FILER value).")
    add("-format", choices=list(CHOICES["format"]), default=S,
        help="Structure format, when the filename does not say.")
    add("-predictions", default=S, metavar="NAME",
        help="Per-configuration prediction filename (default: ATOMDATA_PRED).")
    add("-device", choices=list(CHOICES["device"]), default=S, help="(default: auto)")
    add("-skipmissing", action="store_true", default=S,
        help="Warn instead of failing when a selected configuration has no readable structure.")
    add("-force", action="store_true", default=S,
        help="Redo the run, replacing existing results.")
    add("-q", action="store_true", default=S, help="Suppress progress output.")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="sod_mace_trainlocal.sh",
        allow_abbrev=False,
        description="Learn a per-atom property from sparse ATOMDATA labels using "
        f"frozen MACE descriptors. Options may also be set in a {SETTINGS_FILE} "
        "file in SODPROJECT; anything given on the command line wins.",
    )
    sub = parser.add_subparsers(dest="command", metavar="train|predict", required=True)
    S = argparse.SUPPRESS

    train = sub.add_parser(
        "train", allow_abbrev=False,
        help="Fit readouts from ATOMDATA labels, assess them, and predict.",
        description="Fit one readout per target element from the labelled atoms, "
        "assess it by holding out whole configurations, then predict every "
        "eligible site. Re-running the same command reports that the run is "
        "already done rather than repeating it.",
    )
    add = train.add_argument
    add("-settings", default=S, metavar="FILE",
        help=f"Settings file (default: SODPROJECT/{SETTINGS_FILE} if present).")
    add_common(add)
    add("-property", default=S, metavar="NAME", help="Declared property name.")
    add("-units", default=S, help="Declared units, e.g. ppm.")
    add("-reference", default=S, help="Reference convention, recorded with the model.")
    add("-labels", default=S, metavar="NAME", help="Label filename (default: ATOMDATA).")
    add("-elements", default=S, metavar="LIST",
        help="Comma-separated target elements (default: inferred from the labels).")
    add("-model", default=S, help="MACE foundation model name (default: medium-0b2).")
    add("-checkpoint", default=S, help="Local MACE checkpoint (overrides -model).")
    add("-alpha", type=float, default=S,
        help="Ridge alpha used when there are too few groups to tune (default: 1).")
    add("-groupby", choices=list(CHOICES["groupby"]), default=S,
        help="Validation grouping (default: configuration). Splits are never by atom.")
    add("-outerfolds", type=int, default=S, help="(default: 5)")
    add("-innerfolds", type=int, default=S, help="(default: 3)")
    add("-seed", type=int, default=S, help="(default: 42)")
    add("-nopredict", action="store_true", default=S,
        help="Stop after saving the trained bundle; write no per-atom predictions.")
    add("-embedcheckpoint", action="store_true", default=S,
        help="Copy the foundation checkpoint into the bundle, for an offline model.")

    predict = sub.add_parser(
        "predict", allow_abbrev=False,
        help="Predict from a saved bundle. Needs no labels.",
        description="Predict the trained property for every eligible atom, using a "
        "bundle saved by a previous training run. ATOMDATA is not read and the "
        "model is not modified.",
    )
    add = predict.add_argument
    add("-trained", default=S, required=True, metavar="DIR",
        help="Model directory saved by a training run (the model/ subdirectory).")
    add_common(add)
    return parser


def resolve_levels(level_arg: str | None) -> tuple[Path, list[Path]]:
    """SODPROJECT root and the levels to process, as the other tools resolve them."""
    root = sodpaths.find_project_root(Path.cwd())
    if level_arg:
        return root, _named_level(root, level_arg)
    enclosing = sodpaths.find_level_name(root, Path.cwd())
    if enclosing:
        return root, [root / enclosing]
    levels = sodpaths.level_dirs(root)
    if not levels:
        raise SodLayoutError(f"no nXX/ folders found in {root}")
    return root, levels


def _named_level(root: Path, level_arg: str) -> list[Path]:
    candidate = Path(level_arg)
    level = candidate if candidate.is_absolute() else root / candidate
    if not level.is_dir():
        raise SodLayoutError(f"level directory not found: {level}")
    return [level]


def validate(settings: dict, parser: argparse.ArgumentParser) -> None:
    if settings["outerfolds"] < 2:
        parser.error("outerfolds must be at least 2")
    if settings["innerfolds"] < 2:
        parser.error("innerfolds must be at least 2")
    if settings["alpha"] < 0:
        parser.error("alpha must be non-negative")
    if settings.get("alphagrid") is not None:
        grid = settings["alphagrid"]
        if not grid or any(
            isinstance(a, bool) or not isinstance(a, (int, float)) or a < 0 for a in grid
        ):
            parser.error("ridge.alpha_grid must be a list of non-negative numbers")
        settings["alphagrid"] = [float(a) for a in grid]
    if isinstance(settings.get("elements"), str):
        settings["elements"] = [
            token.strip() for token in settings["elements"].split(",") if token.strip()
        ]
    if settings.get("elements") is not None:
        if not settings["elements"]:
            parser.error("elements must name at least one element")
        settings["elements"] = [str(token) for token in settings["elements"]]


# ── entry point ───────────────────────────────────────────────────────────────


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    given = vars(parser.parse_args(argv))
    command = given.pop("command")
    level_arg = given.pop("level", None)
    explicit_settings = given.pop("settings", None)

    try:
        root, levels = resolve_levels(level_arg)
    except SodLayoutError as exc:
        fail(str(exc))

    if command == "train":
        try:
            settings_path = find_settings_file(root, explicit_settings)
        except SodLayoutError as exc:
            fail(str(exc))
        if settings_path is None:
            check_no_level_settings(levels)
        from_file = load_settings(settings_path, parser) if settings_path else {}
    else:
        settings_path, from_file = None, {}

    settings = {**DEFAULTS, **from_file, **given}
    settings.setdefault("nopredict", False)
    settings.setdefault("trained", None)
    validate(settings, parser)
    args = argparse.Namespace(**settings)
    say = (lambda *_: None) if args.q else (lambda message: print(message))
    if settings_path:
        overridden = sorted(set(from_file) & set(given))
        note = f" (overridden on the command line: {', '.join(overridden)})" if overridden else ""
        say(f"Settings: {settings_path}{note}")

    try:
        import numpy  # noqa: F401
        import pysod.structures  # noqa: F401

        from pysod.mace import trainlocal
    except ImportError as exc:
        fail(
            f"the MACE stack is not available in this interpreter ({sys.executable}).\n"
            f"       {exc}\n"
            "       Install torch, ase, mace-torch and numpy, or run with an "
            "interpreter that has them\n"
            "       (see pysod/README.md)."
        )

    from pysod.structures import TrainLocalError

    try:
        if command == "train":
            trainlocal.train(
                root, levels, out=args.out,
                structure=args.structure, structure_format=args.format,
                labels=args.labels, elements=args.elements,
                property_name=args.property, units=args.units,
                reference=args.reference, model=args.model,
                checkpoint=args.checkpoint, device=args.device,
                readout=args.readout, alpha=args.alpha, alpha_grid=args.alphagrid,
                group_by=args.groupby, outer_folds=args.outerfolds,
                inner_folds=args.innerfolds, seed=args.seed,
                write_predictions=not args.nopredict,
                predictions_name=args.predictions,
                embed_checkpoint=args.embedcheckpoint,
                skip_missing=args.skipmissing, force=args.force,
                settings_text=resolved_settings_yaml(vars(args)), say=say,
            )
        else:
            predictions = trainlocal.predict(
                args.trained, root, levels, out=args.out,
                structure=args.structure, structure_format=args.format,
                predictions_name=args.predictions, device=args.device,
                skip_missing=args.skipmissing, force=args.force, say=say,
            )
            if predictions.skipped:
                print(
                    f"Warning: {len(predictions.skipped)} configuration(s) were "
                    "skipped and have no predictions.", file=sys.stderr,
                )
    except (SodLayoutError, TrainLocalError, ValueError) as exc:
        fail(str(exc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
