#!/usr/bin/env python3
"""MACE machine-learning-potential energies and relaxation for SOD configurations.

The command-line skin over :func:`pysod.mace.run.evaluate`: argparse, the
settings file, and printing.  The workflow itself is importable and returns
objects, so a notebook calls it directly rather than synthesising an ``argv``.

Like the shell collectors it supports both invocation modes:

    cd SODPROJECT      && sod_mace_run.sh        # every nXX/ level in turn
    cd SODPROJECT/n04  && sod_mace_run.sh        # that level only
    cd anywhere        && sod_mace_run.sh n04    # a named level

Run it with an interpreter that has the MLIP stack installed; see pysod/README.md.
"""

from __future__ import annotations

import argparse
import os
import sys
import sysconfig
from pathlib import Path

import pysod.cell as cellparams
import pysod.paths as sodpaths
from pysod.paths import SodLayoutError
from pysod.mace.run import (
    FORMER_SETTINGS_FILES,
    SETTINGS_FILE,
    RunOptions,
)

def ensure_cu13_loader_path() -> None:
    """Expose the CUDA 13 cuEquivariance wheel libraries before torch is imported.

    The cu13 ops wheel can fail to load libraries such as libnvrtc.so.13 unless
    they are on LD_LIBRARY_PATH when the process starts, so the interpreter is
    re-executed once with the path prepended.  Called explicitly from main()
    rather than at import time, and only when it can matter.
    """
    cu13_lib = Path(sysconfig.get_paths()["purelib"]) / "nvidia" / "cu13" / "lib"
    if not cu13_lib.is_dir() or os.environ.get("NV_CUEQ_REEXEC") == "1":
        return
    current = os.environ.get("LD_LIBRARY_PATH", "")
    if str(cu13_lib) in current.split(":"):
        return
    environment = os.environ.copy()
    environment["LD_LIBRARY_PATH"] = f"{cu13_lib}:{current}" if current else str(cu13_lib)
    environment["NV_CUEQ_REEXEC"] = "1"
    os.execvpe(sys.executable, [sys.executable, *sys.argv], environment)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = build_parser()
    return parser.parse_args(argv)


# Every option defaults to SUPPRESS so the namespace records only what the user
# actually typed; the rest is filled from mace_run_settings.yaml, then DEFAULTS.
DEFAULTS: dict[str, object] = {
    "model": "medium-0b2",
    "checkpoint": None,
    "device": "cuda",
    "batch": 16,
    "relax": False,
    "relaxcell": False,
    "writerelaxed": True,
    "pressure": 0.0,
    "lattice": None,
    "batchmode": "fixed",
    "fmax": 0.05,
    "maxsteps": 200,
    "structure": None,
    "cueq": "auto",
    "force": False,
    "q": False,
}

CHOICES: dict[str, tuple[str, ...]] = {
    "device": ("cuda", "cpu"),
    "cueq": ("on", "off", "auto"),
    "batchmode": ("fixed", "refill"),
    "lattice": cellparams.LATTICE_SYSTEMS,
}

TYPES: dict[str, type] = {
    "model": str,
    "checkpoint": str,
    "device": str,
    "batch": int,
    "relax": bool,
    "relaxcell": bool,
    "writerelaxed": bool,
    "pressure": float,
    "lattice": str,
    "batchmode": str,
    "fmax": float,
    "maxsteps": int,
    "structure": str,
    "cueq": str,
    "force": bool,
    "q": bool,
}


BOOLEAN_WORDS = {
    "yes": True, "no": False,
    "true": True, "false": False,
    "on": True, "off": False,
}


def boolean_word(text: str) -> bool:
    """Parse a yes/no option value.

    Booleans elsewhere are ``store_true`` flags, but an option that defaults to
    true needs a value to switch it off, so it takes the same words YAML 1.1
    accepts for a boolean.
    """
    try:
        return BOOLEAN_WORDS[text.strip().lower()]
    except KeyError:
        raise argparse.ArgumentTypeError(
            f"expected one of {', '.join(BOOLEAN_WORDS)}, got {text!r}"
        ) from None


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="sod_mace_run.sh",
        allow_abbrev=False,
        description="MACE energies and optional relaxations over SOD configurations. "
        f"Options may also be set in a {SETTINGS_FILE} file; anything given on the "
        "command line wins.",
        epilog="Run from SODPROJECT or a composition level. Reads the generated structures "
        "and writes ENERGIES and any requested relaxation outputs.",
    )
    add = parser.add_argument
    add("level", nargs="?", default=argparse.SUPPRESS,
        help="Level directory (e.g. n04). Default: inferred from the working directory.")
    add("-model", default=argparse.SUPPRESS,
        help="MACE foundation model name (default: medium-0b2).")
    add("-checkpoint", default=argparse.SUPPRESS,
        help="Local torch-serialised MACE model (overrides -model).")
    add("-device", choices=list(CHOICES["device"]), default=argparse.SUPPRESS,
        help="(default: cuda)")
    add("-batch", type=int, default=argparse.SUPPRESS,
        help="Maximum structures per batch (default: 16).")
    add("-relax", action="store_true", default=argparse.SUPPRESS,
        help="FIRE2 relaxation of atomic positions (default: single point).")
    add("-relaxcell", action="store_true", default=argparse.SUPPRESS,
        help="Also relax the cell, driven by the MACE stress (needs -relax).")
    add("-writerelaxed", type=boolean_word, metavar="yes|no", default=argparse.SUPPRESS,
        help="Write the relaxed geometry into each cYY/ (default: yes). "
        "'no' keeps ENERGIES and MACE_RELAXATION.dat but writes no per-configuration "
        "structure, for runs with too many configurations to keep one file each.")
    add("-pressure", type=float, default=argparse.SUPPRESS,
        help="Target external pressure in GPa for -relaxcell (default: 0).")
    add("-lattice", choices=list(CHOICES["lattice"]), default=argparse.SUPPRESS,
        help="Lattice system; also writes nXX/CELL in the sod_*_cell.sh columns.")
    add("-batchmode", choices=list(CHOICES["batchmode"]), default=argparse.SUPPRESS,
        help="Batch scheduling during relaxation. fixed: independent chunks. "
        "refill: keep the batch full as structures converge (implies an initial "
        "energy/force cache; faster for many configurations). (default: fixed)")
    add("-fmax", type=float, default=argparse.SUPPRESS,
        help="Force convergence, eV/A (default: 0.05).")
    add("-maxsteps", type=int, default=argparse.SUPPRESS,
        help="Maximum relaxation steps (default: 200).")
    add("-structure", default=argparse.SUPPRESS,
        help="Structure filename in each cYY/ (default: from the INSOD FILER value).")
    add("-cueq", choices=list(CHOICES["cueq"]), default=argparse.SUPPRESS,
        help="(default: auto)")
    add("-force", action="store_true", default=argparse.SUPPRESS,
        help="Overwrite existing MACE result files.")
    add("-q", action="store_true", default=argparse.SUPPRESS,
        help="Suppress progress output.")
    return parser


def find_settings_file(root: Path, level: Path | None) -> Path | None:
    """Locate mace_run_settings.yaml: nXX/ wins over SODPROJECT, as INSQS does.

    A leftover mace_run_settings.yaml is refused rather than ignored.  Ignoring it
    would run with defaults and never say so, which is a worse failure than
    stopping: the run would look fine and be configured wrongly.
    """
    for directory in (level, root):
        if directory is None:
            continue
        candidate = directory / SETTINGS_FILE
        if candidate.is_file():
            return candidate
    stale = [
        directory / name
        for directory in (level, root)
        if directory is not None
        for name in FORMER_SETTINGS_FILES
        if (directory / name).is_file()
    ]
    if stale:
        fail(
            f"found {stale[0]}, which is no longer read.\n"
            f"       The settings file is named after the wrapper, which is now\n"
            f"       sod_mace_run.sh, so the file is {SETTINGS_FILE}.\n"
            f"       Rename it:  mv {stale[0]} {stale[0].parent / SETTINGS_FILE}"
        )
    return None


def load_settings(path: Path, parser: argparse.ArgumentParser) -> dict[str, object]:
    """Read and validate mace_run_settings.yaml into a settings dict."""
    try:
        import yaml
    except ImportError:
        fail(
            f"{path} found but PyYAML is not installed in {sys.executable}.\n"
            "       Install it with: pip install pyyaml"
        )
    try:
        data = yaml.safe_load(path.read_text())
    except yaml.YAMLError as exc:
        parser.error(f"could not parse {path}:\n{exc}")
    if data is None:
        return {}
    if not isinstance(data, dict):
        parser.error(f"{path} must contain a mapping of option names to values")

    unknown = sorted(set(data) - set(DEFAULTS))
    if unknown:
        parser.error(
            f"unknown option(s) in {path}: {', '.join(unknown)}. "
            f"Valid keys: {', '.join(sorted(DEFAULTS))}"
        )

    settings: dict[str, object] = {}
    for key, value in data.items():
        if value is None:
            continue
        expected = TYPES[key]
        # YAML 1.1 reads bare on/off/yes/no as booleans, so `cueq: off` arrives
        # as False rather than "off". Map it back for keys that accept on/off.
        if expected is str and isinstance(value, bool) and key in CHOICES:
            spelled = "on" if value else "off"
            if spelled in CHOICES[key]:
                value = spelled
        if expected is bool and not isinstance(value, bool):
            parser.error(f"{path}: '{key}' must be true or false, got {value!r}")
        if expected is int and (isinstance(value, bool) or not isinstance(value, int)):
            parser.error(f"{path}: '{key}' must be a whole number, got {value!r}")
        if expected is float:
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                parser.error(f"{path}: '{key}' must be a number, got {value!r}")
            value = float(value)
        if expected is str and not isinstance(value, str):
            parser.error(f"{path}: '{key}' must be text, got {value!r}")
        if key in CHOICES and value not in CHOICES[key]:
            parser.error(
                f"{path}: '{key}' must be one of {', '.join(CHOICES[key])}, got {value!r}"
            )
        settings[key] = value
    return settings


def validate(settings: dict[str, object], parser: argparse.ArgumentParser) -> None:
    if settings["batch"] < 1:
        parser.error("batch must be at least 1")
    if settings["fmax"] <= 0:
        parser.error("fmax must be positive")
    if settings["maxsteps"] < 1:
        parser.error("maxsteps must be at least 1")
    if settings["batchmode"] != "fixed" and not settings["relax"]:
        parser.error("batchmode refill only applies with relax")
    if settings["relaxcell"] and not settings["relax"]:
        parser.error("relaxcell only applies with relax")
    if not settings["writerelaxed"] and not settings["relax"]:
        parser.error("writerelaxed only applies with relax")
    if settings["pressure"] and not settings["relaxcell"]:
        parser.error("pressure only applies with relaxcell")
    if settings["lattice"] and not settings["relaxcell"]:
        # With a fixed cell every row of CELL would be identical.
        parser.error("lattice only applies with relaxcell")


def fail(message: str) -> None:
    print(f"Error: {message}", file=sys.stderr)
    raise SystemExit(1)


def resolve_levels(level_arg: str | None) -> tuple[Path, list[Path]]:
    """Return the SODPROJECT root and the level directories to process."""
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
    parser = build_parser()
    given = vars(parser.parse_args(argv))
    level_arg = given.pop("level", None)

    try:
        root, levels = resolve_levels(level_arg)
    except SodLayoutError as exc:
        fail(str(exc))

    # A settings file is looked up in the single level being processed, else in
    # SODPROJECT. Command-line options always win over the file.
    settings_path = find_settings_file(root, levels[0] if len(levels) == 1 else None)
    from_file = load_settings(settings_path, parser) if settings_path else {}
    settings = {**DEFAULTS, **from_file, **given}
    validate(settings, parser)
    args = argparse.Namespace(**settings)
    say = (lambda *_: None) if args.q else (lambda message: print(message))
    if settings_path:
        overridden = sorted(set(from_file) & set(given))
        note = f" (overridden on the command line: {', '.join(overridden)})" if overridden else ""
        say(f"Settings: {settings_path}{note}")

    # Re-executing the interpreter to fix LD_LIBRARY_PATH is something only a
    # program may do: it would take a notebook's kernel with it, so it lives
    # here rather than in the workflow.
    if args.cueq != "off" and args.device == "cuda":
        ensure_cu13_loader_path()

    from pysod.mace import run as workflow

    options = RunOptions(
        model=args.model, checkpoint=args.checkpoint, device=args.device,
        batch=args.batch, relax=args.relax, relaxcell=args.relaxcell,
        writerelaxed=args.writerelaxed, pressure=args.pressure,
        lattice=args.lattice, batchmode=args.batchmode, fmax=args.fmax,
        maxsteps=args.maxsteps, structure=args.structure, cueq=args.cueq,
        force=args.force,
    )
    try:
        results = workflow.evaluate(root, levels, options=options, say=say)
    except SodLayoutError as exc:
        fail(str(exc))
    return 0 if results.ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
