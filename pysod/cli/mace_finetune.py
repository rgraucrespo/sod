#!/usr/bin/env python3
"""Fine-tune MACE on the DFT you already calculated for a SOD study.

A SOD study enumerates an ensemble, chooses a subset to calculate -- with
``sod_mace_confselect.sh``, or any other way -- and runs DFT on it.  Those
relaxations are already paid for and they are exactly this system's chemistry.
Fine-tuning on them gives a potential that ranks *these* configurations
properly; ``sod_mace_run.sh -checkpoint`` then re-ranks the whole ensemble.

    cd SODPROJECT
    sod_mace_finetune.sh scan                        # what DFT is here
    sod_mace_finetune.sh crossval -folds 5           # how good would it be?
    sod_mace_finetune.sh train                       # the model you deploy
    sod_mace_run.sh -checkpoint finetune/mace_finetuned.model -relax

Like the other post-processing tools it runs from SODPROJECT/ (every nXX/), from
SODPROJECT/nXX/ (that level only), or on a named level.  Options may also be set
in a mace_finetune_settings.yaml file; anything on the command line wins.

``scan`` needs only numpy, ASE and mace-torch.  Everything that trains or scores
also needs nvalchemi-toolkit; see pysod/README.md.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pysod.paths as sodpaths
from pysod.paths import SodLayoutError

SETTINGS_FILE = "mace_finetune_settings.yaml"

# The settings file is grouped by topic and the command line is flat; SCHEMA maps
# one onto the other and is also what validates the file.
SCHEMA: dict[str, dict[str, tuple[str, type]]] = {
    "data": {
        "source": ("source", str),
        "configs": ("configs", str),
        "sample": ("sample", str),
        "allowincomplete": ("allowincomplete", bool),
    },
    "foundation": {
        "model": ("model", str),
        "checkpoint": ("checkpoint", str),
        "device": ("device", str),
    },
    "training": {
        "steps": ("steps", int),
        "batch": ("batch", int),
        "mode": ("mode", str),
        "lr": ("lr", float),
        "seed": ("seed", int),
        "folds": ("folds", int),
        "reporter": ("reporter", str),
    },
    "output": {
        "out": ("out", str),
        "export": ("export", str),
        "keepdata": ("keepdata", bool),
        "overwrite": ("force", bool),
    },
}

DEFAULTS: dict[str, object] = {
    "source": None, "configs": None, "sample": "displacement:0.02",
    "allowincomplete": False,
    "model": "medium-0b2", "checkpoint": None, "device": "auto",
    "steps": 16000, "batch": 8, "mode": "last-block", "lr": None,
    "seed": 0, "folds": 5, "reporter": "both",
    "out": None, "export": None, "keepdata": False, "force": False,
    "weights": None, "label": None, "verify": 3, "spansample": 12, "q": False,
}

CHOICES: dict[str, tuple[str, ...]] = {
    "device": ("auto", "cuda", "cpu"),
    "mode": ("readout", "last-block", "full"),
    "reporter": ("rich", "tb", "both", "none"),
}

# Where each command writes when -out is not given.
DEFAULT_OUT = {"scan": None, "train": "finetune", "crossval": "crossval",
               "score": "score"}


def fail(message: str) -> None:
    print(f"Error: {message}", file=sys.stderr)
    raise SystemExit(1)


# ── command line ──────────────────────────────────────────────────────────────


def add_common(parser: argparse.ArgumentParser) -> None:
    """Options every command shares.  SUPPRESS keeps the settings merge honest."""
    S = argparse.SUPPRESS
    add = parser.add_argument
    add("level", nargs="?", default=S,
        help="Level directory (e.g. n04). Default: inferred from the working directory.")
    add("-settings", default=S, metavar="FILE",
        help=f"Settings file (default: SODPROJECT/{SETTINGS_FILE} if present).")
    add("-configs", default=S, metavar="FILE",
        help="Restrict to the configurations listed in this file, in the format "
             "sod_mace_confselect.sh writes (nXX/cYY per line). Default: every "
             "configuration that carries DFT output.")
    add("-source", default=S, metavar="NAME",
        help="Reference file in each cYY/: vasprun.xml, OUTCAR, or an "
             "ASE-readable trajectory. Default: probe for them in that order.")
    add("-allowincomplete", action="store_true", default=S,
        help="Keep relaxations that did not terminate normally. Their frames are "
             "used for training; their endpoints are never treated as relaxed.")
    add("-q", action="store_true", default=S, help="Suppress progress output.")


def add_model_args(parser: argparse.ArgumentParser) -> None:
    """Options shared by every command that builds training data from the tree.

    ``-sample`` is not among ``add_common``'s: ``scan`` reads whole trajectories
    to measure the relaxation path, so a sampling strategy means nothing there.
    """
    S = argparse.SUPPRESS
    add = parser.add_argument
    add("-sample", default=S, metavar="SPEC",
        help="Frame sampling: all | stride:N | displacement:D | fmax:N "
             "(default displacement:0.02).")
    add("-model", default=S, help="MACE foundation model (default: medium-0b2).")
    add("-checkpoint", default=S,
        help="Local MACE model to start from, instead of a foundation model.")
    add("-device", choices=("auto", "cuda", "cpu"), default=S, help="(default: auto)")
    add("-batch", type=int, default=S,
        help="Structures per batch (default: 8).")
    add("-out", default=S, metavar="DIR", help="Run directory.")
    add("-keepdata", action="store_true", default=S,
        help="Keep the intermediate Zarr training store.")
    add("-force", action="store_true", default=S,
        help="Replace an existing run directory.")


def add_training_args(parser: argparse.ArgumentParser) -> None:
    S = argparse.SUPPRESS
    add = parser.add_argument
    add("-steps", type=int, default=S,
        help="Optimizer-step budget (default: 16000). Steps, not epochs: frame "
             "sampling changes the steps per epoch threefold.")
    add("-mode", choices=("readout", "last-block", "full"), default=S,
        help="Which parameters to train (default: last-block).")
    add("-lr", type=float, default=S, help="Learning rate (default: 3e-4).")
    add("-reporter", choices=("rich", "tb", "both", "none"), default=S,
        help="(default: both)")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="sod_mace_finetune.sh", allow_abbrev=False,
        description="Fine-tune a MACE foundation model on the DFT relaxations of "
                    "a SOD study, and export a checkpoint sod_mace_run.sh can use.")
    commands = parser.add_subparsers(dest="command", required=True, metavar="COMMAND")

    scan = commands.add_parser(
        "scan", help="report what DFT reference data is present and usable")
    add_common(scan)
    scan.add_argument("-spansample", type=int, default=argparse.SUPPRESS,
                      metavar="N",
                      help="Trajectories to read for the relaxation-path check "
                           "(default 12; 0 to skip).")

    train = commands.add_parser(
        "train", help="train on every configuration and export a native MACE model")
    add_common(train)
    add_model_args(train)
    add_training_args(train)
    train.add_argument("-export", default=argparse.SUPPRESS, metavar="FILE",
                       help="Where to write the native MACE model "
                            "(default: <out>/mace_finetuned.model).")
    train.add_argument("-verify", type=int, default=argparse.SUPPRESS, metavar="N",
                       help="Structures used for the export round-trip check "
                            "(default 3; 0 to skip).")

    crossval = commands.add_parser(
        "crossval", help="k-fold held-out accuracy, every configuration held out once")
    add_common(crossval)
    add_model_args(crossval)
    add_training_args(crossval)
    crossval.add_argument("-folds", type=int, default=argparse.SUPPRESS,
                          help="(default: 5)")
    crossval.add_argument("-seed", type=int, default=argparse.SUPPRESS,
                          help="Fold assignment seed (default: 0).")

    score = commands.add_parser(
        "score", help="single-point metrics for one model at the DFT geometries")
    add_common(score)
    add_model_args(score)
    score.add_argument("-weights", default=argparse.SUPPRESS, metavar="FILE",
                       help="Fine-tuned weights to apply. Omit to score the "
                            "pretrained model, which is the baseline to beat.")
    score.add_argument("-label", default=argparse.SUPPRESS,
                       help="Name for this model in the report.")
    return parser


# ── plumbing ──────────────────────────────────────────────────────────────────


def resolve_levels(root: Path, level_arg: str | None) -> list[Path]:
    """The same two invocation modes as every other post-processing script."""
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


def merge_settings(parser, given: dict, settings_path, say) -> argparse.Namespace:
    import pysod.settings as sodsettings

    from_file = (sodsettings.load(settings_path, SCHEMA, CHOICES, parser)
                 if settings_path else {})
    if settings_path:
        overridden = sorted(set(from_file) & set(given))
        note = (f" (overridden on the command line: {', '.join(overridden)})"
                if overridden else "")
        say(f"Settings: {settings_path}{note}")
    return argparse.Namespace(**{**DEFAULTS, **from_file, **given})


def main(argv: list[str] | None = None) -> int:
    import pysod.settings as sodsettings

    parser = build_parser()
    given = vars(parser.parse_args(argv))
    command = given.pop("command")
    level_arg = given.pop("level", None)
    explicit_settings = given.pop("settings", None)

    try:
        root = sodpaths.find_project_root(Path.cwd())
        levels = resolve_levels(root, level_arg)
        # nXX/ wins over SODPROJECT, as INSQS does and sod_mace_run.sh does.
        settings_path = None
        if explicit_settings:
            settings_path = sodsettings.find_file(root, explicit_settings, SETTINGS_FILE)
        else:
            for directory in ([levels[0]] if len(levels) == 1 else []) + [root]:
                found = sodsettings.find_file(directory, None, SETTINGS_FILE)
                if found is not None:
                    settings_path = found
                    break
    except (SodLayoutError, FileNotFoundError) as exc:
        fail(str(exc))

    quiet = given.get("q", False)
    say = (lambda *_: None) if quiet else print
    args = merge_settings(parser, given, settings_path, say)

    try:
        import numpy  # noqa: F401
        import ase    # noqa: F401
        import mace   # noqa: F401

        from pysod.mace import descriptors, finetune
    except ImportError as exc:
        fail(
            f"the MACE stack is not available in this interpreter ({sys.executable}).\n"
            f"       {exc}\n"
            "       Install numpy, torch, ase and mace-torch (see pysod/README.md)."
        )

    try:
        device = descriptors.resolve_device(args.device)
    except Exception as exc:
        fail(str(exc))

    # A typo in -sample must be an error before a single trajectory is read, let
    # alone before a model is loaded.
    if command != "scan":
        try:
            finetune.frames.parse_strategy(args.sample)
        except ValueError as exc:
            fail(str(exc))

    configs = None
    if args.configs:
        try:
            configs = finetune.read_config_list(args.configs)
        except SodLayoutError as exc:
            fail(str(exc))
        say(f"Restricted to {len(configs)} configuration(s) from {args.configs}")

    common = {"source": args.source, "configs": configs,
              "allow_incomplete": bool(args.allowincomplete), "say": say}

    if command == "scan":
        try:
            finetune.scan(root, levels, span_sample=args.spansample, **common)
        except (SodLayoutError, ValueError) as exc:
            fail(str(exc))
        return 0

    # Everything past here trains or scores, and needs the full stack.
    try:
        import nvalchemi  # noqa: F401

        from pysod.mace.backend import check_private_api
    except ImportError as exc:
        fail(
            f"nvalchemi-toolkit is not available in this interpreter "
            f"({sys.executable}).\n"
            f"       {exc}\n"
            "       'scan' works without it; training and scoring do not.\n"
            "       See pysod/README.md for the stack this needs."
        )
    try:
        check_private_api()
    except RuntimeError as exc:
        fail(str(exc))

    out = Path(args.out) if args.out else Path(DEFAULT_OUT[command])
    try:
        sodpaths.prepare_run_dir(out, bool(args.force), finetune.RUN_MARKERS)
    except SodLayoutError as exc:
        fail(str(exc))

    try:
        reference = descriptors.resolve_checkpoint(args.model, args.checkpoint)
    except Exception as exc:
        fail(str(exc))
    say(f"Starting model: {reference.describe()}")
    start_from = args.checkpoint or args.model
    # A floating model name resolves through MACE's cache to whatever is there
    # today, and a local file can hold different bytes after a retrain, so the
    # digest travels with the run rather than only the name that was typed.
    provenance = {"source": reference.source, "path": str(reference.path),
                  "sha256": reference.digest, "size": reference.size}

    if command == "score" and args.weights and not Path(args.weights).is_file():
        fail(f"-weights file not found: {args.weights}")

    shared = {**common, "sample": args.sample, "batch_size": args.batch,
              "checkpoint": start_from, "device": device,
              "keepdata": bool(args.keepdata), "out": out,
              "provenance": provenance}
    training = {"steps": args.steps, "mode": args.mode, "lr": args.lr,
                "reporter": args.reporter, "force": bool(args.force)}

    try:
        if command == "train":
            run = finetune.train(root, levels, verify=args.verify,
                                 export=args.export, **shared, **training)
            say("")
            say(f"Trained on {run.n_configs} configurations "
                f"({run.n_frames} frames), {run.config['total_steps']} optimizer "
                f"steps.")
            say("This model has seen every configuration, so its accuracy is not "
                "measurable")
            say("on this data -- run 'crossval' at the same settings for that.")
            say("")
            say("To re-rank the whole ensemble with it, from SODPROJECT:")
            say(f"  sod_mace_run.sh -checkpoint {run.exported} -relax")
        elif command == "crossval":
            finetune.crossval(root, levels, folds=args.folds, seed=args.seed,
                              **shared, **training)
        else:                       # score
            finetune.score_model(root, levels, weights=args.weights,
                                 label=args.label, **shared)
    except (SodLayoutError, ValueError) as exc:
        fail(str(exc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
