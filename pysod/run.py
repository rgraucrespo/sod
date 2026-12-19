"""Running SOD's compiled side from Python.

The enumeration, sampling and statistical-mechanics programs are driven through
the ``bin/sod_*.sh`` wrappers, and so is this module: it runs the *scripts*, not
``combsod`` and ``genersod`` directly.  That is the rule in ``AGENTS.md``, and
the reason for it survives the move to Python -- the wrappers hold the
working-directory logic, the FILER handling and the chaining of executables, and
a second implementation of those in another language is a second thing to keep
correct.

    from pysod import run
    run.comb(project)                      # enumerate: ENSEMBLE, EQMATRIX, ...
    run.gener(project / "n04")             # materialise that level's cYY/
    run.stat(project / "n04")              # thermodynamics from its ENERGIES

**Every call reports failure.**  A wrapper that exits nonzero raises
:class:`SodRunError` carrying its output.  This is the whole point of the module
from a notebook's side: ``!sod_comb.sh`` in Jupyter discards the exit status, so
a failed enumeration looks like a successful one and the next cell reads a stale
ENSEMBLE.

**A step that is already done is not repeated.**  ``comb`` and ``gener`` are
expensive and deterministic, so they follow the rule ``make`` has always used:
outputs that exist and are newer than the inputs they were made from are up to
date, and are left alone unless ``force``.  Nothing new is recorded on disk to
support that -- the files are their own evidence.  An output *older* than its
input is the interesting case, and it is reported rather than used.

Not to be confused with :mod:`pysod.mace.run`, which is the MACE calculator.
This module is the compiled side; that one is one of the calculators it feeds.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

import pysod.paths as sodpaths
from pysod.paths import SodLayoutError

# The wrappers this module knows how to run. Everything else goes through
# run_script() by name, so a new wrapper needs no change here.
COMB = "sod_comb.sh"
GENER = "sod_gener.sh"
STAT = "sod_stat.sh"


class SodRunError(Exception):
    """A wrapper ran and failed.  Carries what it printed."""

    def __init__(self, message: str, result: "ScriptRun | None" = None):
        super().__init__(message)
        self.result = result


@dataclass
class ScriptRun:
    """One invocation of a ``bin/sod_*.sh`` wrapper."""

    script: str
    args: list = field(default_factory=list)
    cwd: Path | None = None
    returncode: int = 0
    # Out of the repr: these hold everything the wrapper printed, and a
    # notebook cell that ends on a ScriptRun would otherwise echo the whole
    # enumeration log a second time. Read them through `output`.
    stdout: str = field(default="", repr=False)
    stderr: str = field(default="", repr=False)
    skipped: str | None = None

    @property
    def ok(self) -> bool:
        return self.returncode == 0

    @property
    def output(self) -> str:
        """Everything the run printed, in the order a terminal would show it."""
        return self.stdout + self.stderr


# ── finding the wrappers ──────────────────────────────────────────────────────


def bin_dir() -> Path:
    """Where the ``sod_*.sh`` wrappers are.

    ``SOD_BIN`` wins, then the ``bin/`` beside this package -- which is what a
    ``git clone && make`` tree looks like -- and finally whatever directory
    holds the ``sod_comb.sh`` on ``PATH``.  The order matters: a developer
    working in a source tree should get that tree's scripts rather than an
    older installed copy.
    """
    override = os.environ.get("SOD_BIN")
    if override:
        directory = Path(override).expanduser()
        if not (directory / COMB).is_file():
            raise SodLayoutError(
                f"SOD_BIN is set to {directory}, which holds no {COMB}.\n"
                "       Point it at the bin/ directory of a built SOD tree."
            )
        return directory

    beside = Path(__file__).resolve().parent.parent / "bin"
    if (beside / COMB).is_file():
        return beside

    found = shutil.which(COMB)
    if found:
        return Path(found).resolve().parent

    raise SodLayoutError(
        "cannot find SOD's bin/ directory.\n"
        f"       Looked for {COMB} in $SOD_BIN, beside the pysod package, and "
        "on $PATH.\n"
        "       Build SOD first (make), then either add its bin/ to PATH or "
        "set SOD_BIN."
    )


def script_path(name: str) -> Path:
    """The wrapper called ``name``, or a message saying what to build."""
    path = bin_dir() / name
    if not path.is_file():
        raise SodLayoutError(
            f"{name} not found in {bin_dir()}.\n"
            "       This SOD tree may not be built, or may predate that script."
        )
    return path


def available() -> dict:
    """Which wrappers and compiled programs this tree actually has.

    Worth a notebook's first cell: a missing ``combsod`` is better discovered
    before the enumeration than during it.
    """
    try:
        directory = bin_dir()
    except SodLayoutError:
        return {}
    names = ["combsod", "genersod", "statsod", COMB, GENER, STAT]
    return {name: (directory / name).is_file() for name in names}


# ── running one ───────────────────────────────────────────────────────────────


def run_script(name: str, args=(), *, cwd=None, check: bool = True,
               capture: bool = True, say=print) -> ScriptRun:
    """Run a wrapper and return what it did.

    ``check`` raises on a nonzero exit, which is the default because the
    alternative -- returning quietly and letting the caller forget to look -- is
    the failure this module exists to prevent.  ``capture=False`` lets the
    output stream to the terminal instead, for a long run somebody is watching.
    """
    args = [str(argument) for argument in args]
    directory = Path(cwd) if cwd is not None else Path.cwd()
    if not directory.is_dir():
        raise SodLayoutError(f"working directory not found: {directory}")
    command = [str(script_path(name)), *args]

    say(f"$ {name} {' '.join(args)}".rstrip() + f"    (in {directory})")
    completed = subprocess.run(
        command, cwd=str(directory), text=True,
        stdout=subprocess.PIPE if capture else None,
        stderr=subprocess.PIPE if capture else None,
    )
    result = ScriptRun(
        script=name, args=args, cwd=directory, returncode=completed.returncode,
        stdout=completed.stdout or "", stderr=completed.stderr or "",
    )
    if check and not result.ok:
        tail = "\n".join(result.output.splitlines()[-12:])
        raise SodRunError(
            f"{name} failed (exit {result.returncode}) in {directory}.\n{tail}",
            result,
        )
    return result


# ── up-to-date rules ──────────────────────────────────────────────────────────


def _newest(paths) -> float | None:
    times = [path.stat().st_mtime for path in paths if path.is_file()]
    return max(times) if times else None


def _oldest(paths) -> float | None:
    times = [path.stat().st_mtime for path in paths if path.is_file()]
    return min(times) if times else None


def _generation_current(level: Path, directories: list[Path]) -> bool:
    """Check the files genersod writes, including calculator-specific inputs."""
    root = sodpaths.find_project_root(level)
    insod = root / "INSOD"
    filer = sodpaths.read_filer(insod)
    products = {
        0: ["configuration.cif"], 1: ["input.gin"], 2: ["in.lammps", "conf.data"],
        11: ["POSCAR"], 12: ["castep.cell"], 13: ["pw.in"],
    }.get(filer)
    if not products:
        return False
    inputs = [level / "ENSEMBLE", insod, root / "SGO", root / "supercell.cif"]
    if filer in (1, 2, 12, 13):
        template = root / ("template_" + products[0])
        inputs.append(template)
        if filer == 1 and template.is_file():
            for line in template.read_text().splitlines():
                if line.lstrip().startswith("library "):
                    library = line.lstrip()[8:].strip()
                    inputs.append(root / library)
                    products.append(library)
                    break
    if filer == 11 and (root / "INCAR").is_file():
        inputs.append(root / "INCAR")
        products.append("INCAR")
    for line in insod.read_text().splitlines():
        for token in line.partition("#")[0].split():
            if token.startswith("@"):
                inputs.append(root / (token[1:] + ".xyz"))
    outputs = [directory / name for directory in directories for name in products]
    return all(path.is_file() for path in inputs) and up_to_date(outputs, inputs)


def up_to_date(outputs, inputs) -> bool:
    """True when every output exists and none is older than any input."""
    outputs, inputs = list(outputs), list(inputs)
    if not outputs or not all(path.is_file() for path in outputs):
        return False
    newest_input = _newest(inputs)
    oldest_output = _oldest(outputs)
    if newest_input is None or oldest_output is None:
        return False
    return oldest_output >= newest_input


# ── the steps ─────────────────────────────────────────────────────────────────


def comb(project, *, args=(), force: bool = False, check: bool = True,
         capture: bool = True, say=print) -> ScriptRun:
    """Enumerate the inequivalent configurations: ``sod_comb.sh``.

    Skipped when the enumeration is already there and newer than the ``INSOD``
    and ``SGO`` it came from.  An ``ENSEMBLE`` older than the ``INSOD`` beside
    it is the case worth catching -- the input was edited after the enumeration
    -- and is reported rather than quietly reused.
    """
    project = Path(project)
    inputs = [project / "INSOD", project / "SGO"]
    for path in inputs:
        if not path.is_file():
            raise SodLayoutError(f"{path.name} not found in {project}")

    levels = sodpaths.level_dirs(project)
    outputs = [project / "EQMATRIX", *[level / "ENSEMBLE" for level in levels]]
    if not force and levels and up_to_date(outputs, inputs):
        say(f"  enumeration in {project} is up to date "
            f"({len(levels)} level(s)); nothing to do")
        return ScriptRun(script=COMB, cwd=project, skipped="up to date")
    if not force and levels and all((level / "ENSEMBLE").is_file() for level in levels):
        say(f"  re-enumerating {project}: INSOD or SGO is newer than the "
            "ENSEMBLE files beside them")

    return run_script(COMB, args, cwd=project, check=check, capture=capture, say=say)


def gener(level, *, choose=None, args=(), force: bool = False,
          check: bool = True, capture: bool = True, say=print) -> ScriptRun:
    """Materialise a level's ``cYY/`` directories: ``sod_gener.sh``.

    Run from the level directory, which is what makes ``genersod`` act on that
    level.  ``choose`` is the list of 1-based configuration indices to generate
    -- what ``sod_mace_confselect.sh`` prints, and what a ``Selection``'s
    ``indices_by_level()`` returns.

    Skipped when the expected calculator files exist and are at least as
    recent as the ensemble, project inputs and calculator templates.  With ``choose`` that means the
    chosen ones; without it, every configuration in the ``ENSEMBLE``.
    """
    level = Path(level)
    ensemble = level / "ENSEMBLE"
    if not ensemble.is_file():
        raise SodLayoutError(
            f"no ENSEMBLE in {level}.\n"
            "       Enumerate first: pysod.run.comb(project)."
        )

    arguments = list(args)
    wanted = None
    if choose is not None:
        wanted = [int(index) for index in choose]
        if not wanted:
            raise ValueError("choose must name at least one configuration")
        arguments = ["-choose", *[str(index) for index in wanted], *arguments]

    existing = dict(sodpaths.config_dirs(level))
    if wanted is None:
        try:
            expected = sodpaths.ensemble_config_count(ensemble)
        except SodLayoutError:
            expected = None
        wanted_indices = list(range(1, expected + 1)) if expected else None
    else:
        wanted_indices = wanted

    if not force and wanted_indices and all(index in existing for index in wanted_indices):
        directories = [existing[index] for index in wanted_indices]
        if _generation_current(level, directories):
            say(f"  {level.name}: {len(wanted_indices)} configuration "
                "director(ies) already generated; nothing to do")
            return ScriptRun(script=GENER, cwd=level, skipped="up to date")

    return run_script(GENER, arguments, cwd=level, check=check, capture=capture, say=say)


def stat(where, *, args=(), check: bool = True, capture: bool = True,
         say=print) -> ScriptRun:
    """Configurational thermodynamics: ``sod_stat.sh``.

    Always runs.  It is cheap, it is deterministic, and it is the step whose
    inputs change most often -- an ``ENERGIES`` that gained a configuration
    since the last time should not be mistaken for work already done.
    """
    return run_script(STAT, args, cwd=Path(where), check=check, capture=capture,
                      say=say)


__all__ = [
    "SodRunError", "ScriptRun", "bin_dir", "script_path", "available",
    "run_script", "up_to_date", "comb", "gener", "stat",
    "COMB", "GENER", "STAT",
]
