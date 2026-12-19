#!/usr/bin/env python3
"""MACE machine-learning-potential energies and relaxation for SOD configurations.

Unlike the bin/sod_*_ener.sh collectors, which harvest output a calculator has
already produced, this *is* the calculator: it walks the ``cYY/`` configuration
directories of a level, evaluates and optionally relaxes each structure, and
writes ``nXX/ENERGIES`` in the same two-column ``m  E`` format as the
collectors, so sod_stat.sh consumes it unchanged.  Hence ``_run`` rather than
``_ener`` in the name.  It does not read ENSEMBLE and knows nothing about
degeneracies.

:func:`evaluate` is the tool, and it is importable: it takes a
:class:`RunOptions` and returns a :class:`RunResults`, so a notebook can run it
without synthesising a command line.  ``pysod.cli.mace_run`` is the
command-line skin over it, and ``sod_mace_run.sh`` is how a user runs it.

    from pysod.mace import run
    results = run.evaluate(project, options=run.RunOptions(relax=True))
    results.levels[0].energies          # {configuration index: energy in eV}

**A run resumes configuration by configuration.**  This is the one tool whose
expensive work is per configuration rather than per run -- a level can be
thousands of relaxations, and a job that dies at 6000 of 10000 should not start
again from zero.  So an existing ``ENERGIES`` written by a run with the same
settings and input hashes is *continued*. The ``# resume:`` record identifies
the model, local checkpoint contents, settings and input structures. Files
without verifiable records require ``force`` to replace.

A configuration counts as done only when everything this run promises for it is
already there -- its energy, its relaxation-table row, its relaxed structure
under ``-writerelaxed yes``, its enthalpy under pressure, and a usable cell when
``-lattice`` asks for one.  Anything less and it is simply recomputed, because
half a configuration's results are worth nothing and finding out later is worse
than paying for it now.

Run it with an interpreter that has the MLIP stack installed; see pysod/README.md.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

import pysod.cell as cellparams
import pysod.paths as sodpaths
from pysod.paths import SodLayoutError

ENERGIES_FILE = "ENERGIES"
ENTHALPIES_FILE = "ENTHALPIES"
RELAXATION_TABLE = "MACE_RELAXATION.dat"
CELL_FILE = "CELL"

# How often a relaxation flushes what has finished so far. Every result file is
# rewritten whole, so a flush costs 12 ms at example02/n16's size (4222
# configurations) -- but a count-based interval would make the total cost grow
# as N^2, seven minutes at 50000 configurations. On a timer the number of
# flushes is set by the clock rather than by N, so the overhead stays a fraction
# of a percent however large the level is: 38 flushes over n16's 19-minute run,
# 0.5 s, 0.04%.
FLUSH_SECONDS = 30.0
SETTINGS_FILE = "mace_run_settings.yaml"
# Both names this file has had before: mace_settings.yaml shipped in 0.91 and
# 0.92, and mace_ener_settings.yaml existed between the two renames of the
# wrapper. A project still holding either would otherwise run with defaults and
# never say so, so its presence is an error rather than something ignored.
FORMER_SETTINGS_FILES = ("mace_ener_settings.yaml", "mace_settings.yaml")

# The machine-readable half of the ENERGIES provenance header: what the numbers
# below it were computed with, so a later run can tell whether it is continuing
# this calculation or starting a different one.
RESUME_PREFIX = "# resume: "
RESUME_VERSION = 2


@dataclass
class RunOptions:
    """Everything that changes what a run computes or writes.

    The command line and the settings file are two ways of filling this in;
    a Python caller fills it in directly.
    """

    model: str = "medium-0b2"
    checkpoint: str | None = None
    device: str = "cuda"
    batch: int = 16
    relax: bool = False
    relaxcell: bool = False
    writerelaxed: bool = True
    pressure: float = 0.0
    lattice: str | None = None
    batchmode: str = "fixed"
    fmax: float = 0.05
    maxsteps: int = 200
    structure: str | None = None
    cueq: str = "auto"
    force: bool = False


@dataclass
class LevelRun:
    """What one level's run produced, and how much of it was already there."""

    level: Path
    energies: dict = field(default_factory=dict)
    enthalpies: dict | None = None
    computed: list = field(default_factory=list)
    resumed: list = field(default_factory=list)
    missing: list = field(default_factory=list)
    ok: bool = True


@dataclass
class RunResults:
    """One entry per level, plus what the run was reading."""

    root: Path
    structure: str
    structure_format: str
    levels: list = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return all(entry.ok for entry in self.levels)

    @property
    def resumed(self) -> int:
        return sum(len(entry.resumed) for entry in self.levels)

    @property
    def computed(self) -> int:
        return sum(len(entry.computed) for entry in self.levels)




# ── resuming, configuration by configuration ──────────────────────────────────


def _digest(path: Path) -> str:
    digest = hashlib.sha256()
    try:
        with path.open("rb") as source:
            for chunk in iter(lambda: source.read(1024 * 1024), b""):
                digest.update(chunk)
    except OSError as exc:
        raise SodLayoutError(f"Cannot fingerprint {path}: {exc}") from exc
    return digest.hexdigest()


def resume_record(options: RunOptions, structure_name: str, ase_format: str,
                  config_dirs=()) -> dict:
    """What the energies in a file were computed with.

    Only what determines the *numbers* is here.  ``-batch``, ``-batchmode``,
    ``-device`` and ``-cueq`` are scheduling and kernel choices that move a
    result in the last bits of a float rather than changing what was asked, and
    ``-writerelaxed`` and ``-lattice`` change which files exist rather than what
    is in them -- those are handled by checking that each configuration's own
    outputs are present, which is exact.  The human-readable header above this
    record keeps naming the backend and the batching, so nothing stops being
    recorded; it stops being *compared*.
    """
    return {
        "version": RESUME_VERSION,
        "mode": ("variable-cell" if options.relaxcell else "fixed-cell") if options.relax
        else "single-point",
        "model": str(options.checkpoint or options.model),
        **({"checkpoint_sha256": _digest(Path(options.checkpoint).expanduser())}
           if options.checkpoint else {}),
        "inputs": {str(index): _digest(directory / structure_name)
                   for index, directory in config_dirs if (directory / structure_name).is_file()},
        "structure": structure_name,
        "format": ase_format,
        **({"fmax": float(options.fmax), "maxsteps": int(options.maxsteps)}
           if options.relax else {}),
        **({"pressure": float(options.pressure)} if options.relaxcell else {}),
    }


def read_energies(path: Path) -> tuple[dict[int, float], dict | None]:
    """Rows and resume record of an ENERGIES file this tool wrote.

    Comment lines are skipped exactly as ``read_energies_file`` in
    ``src/ensemble_io.f90`` skips them, so what this reads back is what statsod
    reads.  A row that cannot be parsed makes the whole file unusable for
    resuming rather than half usable.
    """
    energies: dict[int, float] = {}
    record = None
    try:
        text = path.read_text()
    except OSError:
        return {}, None
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith("#"):
            if line.startswith(RESUME_PREFIX):
                try:
                    record = json.loads(line[len(RESUME_PREFIX):])
                except json.JSONDecodeError:
                    record = None
            continue
        parts = stripped.partition("#")[0].split()
        if len(parts) != 2:
            return {}, None
        try:
            index, energy = int(parts[0]), float(parts[1])
            if index < 1 or index in energies or not math.isfinite(energy):
                return {}, None
            energies[index] = energy
        except ValueError:
            return {}, None
    return energies, record


def read_relaxation_rows(path: Path) -> dict[int, dict]:
    """The per-configuration rows of a MACE_RELAXATION.dat, by configuration."""
    rows: dict[int, dict] = {}
    try:
        lines = path.read_text().splitlines()
    except OSError:
        return {}
    for line in lines:
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        parts = stripped.split()
        if len(parts) < 7:
            continue
        try:
            entry = {
                "index": int(parts[0]),
                "initial_energy": float(parts[1]),
                "final_energy": float(parts[2]),
                "steps": int(parts[4]),
                "final_fmax": float(parts[5]),
                "converged": bool(int(parts[6])),
            }
            if len(parts) >= 11:
                entry["initial_volume"] = float(parts[7])
                entry["final_volume"] = float(parts[8])
                entry["final_cell_force"] = float(parts[9])
                entry["final_pressure"] = float(parts[10])
        except ValueError:
            continue
        rows[entry["index"]] = entry
    return rows


@dataclass
class ResumedResult:
    """A previous run's result for one configuration, read back from its files.

    Carries the fields the writers use, so a resumed configuration and a freshly
    computed one are indistinguishable to ``write_relaxation_table`` and
    ``write_cell_file``.  ``positions`` is deliberately absent: a resumed
    configuration's relaxed structure is already on disk and is never rewritten.
    """

    index: int
    initial_energy: float
    final_energy: float
    steps: int
    final_fmax: float
    converged: bool
    cell: object = None
    initial_volume: float | None = None
    final_volume: float | None = None
    final_cell_force: float | None = None
    final_pressure: float | None = None


def resumable_energies(level: Path, options: RunOptions, structure_name: str,
                       ase_format: str, *, say=None) -> dict[int, float] | None:
    """The energies of a previous run of *this* calculation, or None.

    None means there is nothing here to continue -- no file, a file from a
    different calculation, or one written before resume records existed.  The
    caller then treats the level exactly as it did before: refuse to overwrite
    unless ``force``.
    """
    path = level / ENERGIES_FILE
    if not path.is_file():
        return None
    energies, record = read_energies(path)
    if not energies or not isinstance(record, dict) or not isinstance(record.get("inputs"), dict):
        if say:
            say(f"  {path}: cannot verify energies and input hashes")
        return None
    directories = [(i, d) for i, d in sodpaths.config_dirs(level) if i in energies]
    expected = resume_record(options, structure_name, ase_format, directories)
    # Removing an energy requests a fresh calculation for that row. Only
    # compare the structures whose energies would actually be reused.
    recorded_inputs = record.pop("inputs")
    current_inputs = expected.pop("inputs")
    differences = sodpaths.signature_diff(record, expected)
    for index in energies:
        key = str(index)
        if key not in current_inputs or current_inputs[key] != recorded_inputs.get(key):
            differences.append(f"{structure_name} changed or missing for configuration {index}")
            break
    if differences:
        if say:
            say(f"  {path}: " + ", ".join(differences))
        return None
    return energies


def covers_level(level: Path, energies: dict[int, float]) -> bool:
    """Does an existing ENERGIES already hold a row for every configuration?

    The coarse half of the resume decision, and the cheap half: it compares
    directory names with row indices and reads no structure at all.
    :func:`resume_level` does the exact, per-configuration half later, which
    can still find a row incomplete -- a relaxed structure deleted since.  What
    this is good enough for is knowing that a run has nothing to *add* to a
    level, which is what decides whether its existing summaries can go stale.
    """
    indices = {index for index, _ in sodpaths.config_dirs(level)}
    return bool(indices) and indices <= set(energies)


def resume_level(level: Path, options: RunOptions, structure_name: str,
                 ase_format: str, energies: dict[int, float]):
    """Split a level into what is already done and what still has to be computed.

    Returns ``(done, results, enthalpies)`` where *done* maps configuration
    index to energy and *results* holds a :class:`ResumedResult` per done
    configuration for a relaxation run.  A configuration is only in *done* when
    every output this run promises for it already exists.
    """
    rows = read_relaxation_rows(level / RELAXATION_TABLE) if options.relax else {}
    previous_enthalpies = {}
    if options.relaxcell and options.pressure != 0.0:
        previous_enthalpies, _ = read_energies(level / ENTHALPIES_FILE)
    relaxed_name = relaxed_filename(structure_name) if options.relax else None
    config_dirs = dict(sodpaths.config_dirs(level))

    done: dict[int, float] = {}
    results: dict[int, ResumedResult] = {}
    enthalpies: dict[int, float] = {}
    for index, energy in sorted(energies.items()):
        directory = config_dirs.get(index)
        if directory is None:
            continue
        if not options.relax:
            done[index] = energy
            continue
        row = rows.get(index)
        if row is None:
            continue
        if options.writerelaxed and not (directory / relaxed_name).is_file():
            continue
        if options.relaxcell and "final_volume" not in row:
            continue
        if options.relaxcell and options.pressure != 0.0 and index not in previous_enthalpies:
            continue
        cell = None
        if options.lattice:
            cell = resumed_cell(directory, relaxed_name, structure_name,
                                ase_format, options)
            if cell is None:
                # CELL is derived from geometry, and this configuration's is not
                # recoverable, so it is not done -- it is recomputed.
                continue
        done[index] = energy
        results[index] = ResumedResult(
            index=index, initial_energy=row["initial_energy"],
            final_energy=row["final_energy"], steps=row["steps"],
            final_fmax=row["final_fmax"], converged=row["converged"], cell=cell,
            initial_volume=row.get("initial_volume"), final_volume=row.get("final_volume"),
            final_cell_force=row.get("final_cell_force"),
            final_pressure=row.get("final_pressure"),
        )
        if previous_enthalpies:
            enthalpies[index] = previous_enthalpies[index]
    return done, results, enthalpies


def resumed_cell(directory: Path, relaxed_name: str, structure_name: str,
                 ase_format: str, options: RunOptions):
    """The cell of an already-relaxed configuration, read back from disk.

    Under a variable cell the relaxed structure is the only record of it, so
    without one there is nothing to recover.  Under a fixed cell the geometry
    never moved, so the input structure's cell is the right answer and is always
    available.
    """
    import pysod.structures as structures

    candidates = []
    if options.writerelaxed and relaxed_name:
        candidates.append((directory / relaxed_name, ase_format))
    if not options.relaxcell:
        candidates.append((directory / structure_name, ase_format))
    for path, fmt in candidates:
        if not path.is_file():
            continue
        try:
            structure = structures.read_structure(path, fmt, context=directory.name)
        except structures.TrainLocalError:
            continue
        return structure.atoms.cell.array if hasattr(structure.atoms, "cell") else None
    return None


def relaxed_filename(structure_name: str) -> str:
    """Relaxed geometry sits beside its input under a distinct name.

    POSCAR-in/CONTCAR-out in spirit: never write back over the input, so a
    second run cannot silently relax an already-relaxed structure.
    """
    suffix = Path(structure_name).suffix
    return f"relaxed{suffix}" if suffix else f"relaxed_{structure_name}"


def write_atomic(path: Path, content: str) -> None:
    """Write via a temporary file in the same directory, then rename.

    Every result file is rewritten whole and now rewritten *often* -- see
    ``FLUSH_SECONDS`` -- so the window in which a crash could leave a truncated
    ENERGIES is no longer negligible. ``os.replace`` is atomic within a
    filesystem, and the temporary file is made beside the target so it is the
    same one.
    """
    path = Path(path)
    tmp = path.with_name(f".{path.name}.tmp")
    tmp.write_text(content)
    os.replace(tmp, path)


def write_energies(path: Path, energies: dict[int, float], header: str,
                   resume: dict | None = None) -> None:
    """Two-column ``m  E`` in eV, byte-compatible with the sod_*_ener.sh output.

    ``resume`` adds a second comment line recording what the numbers were
    computed with, which is what lets a later run continue this file instead of
    refusing to touch it.  Both lines are comments: ``read_energies_file`` in
    ``src/ensemble_io.f90`` skips every line beginning with ``#``, however many
    there are, so statsod reads the file exactly as before.
    """
    lines = [f"# {header}\n"]
    if resume is not None:
        # A partial flush only vouches for the rows actually written.
        if "inputs" in resume:
            inputs = {str(i): resume["inputs"][str(i)] for i in energies}
            resume = {**resume, "inputs": inputs}
        lines.append(RESUME_PREFIX + json.dumps(resume, sort_keys=True) + "\n")
    lines += [f"{index}  {energies[index]:.10f}\n" for index in sorted(energies)]
    write_atomic(path, "".join(lines))


def write_relaxation_table(path: Path, results: dict, variable_cell: bool = False) -> None:
    header = (
        "# configuration initial_energy_eV final_energy_eV relaxation_energy_eV "
        "steps final_fmax_eV_A converged"
    )
    if variable_cell:
        header += " initial_volume_A3 final_volume_A3 final_cellforce_eV_A final_pressure_GPa"
    lines = [header + "\n"]
    for index in sorted(results):
        result = results[index]
        row = (
            f"{index:6d} {result.initial_energy:18.10f} {result.final_energy:18.10f} "
            f"{result.final_energy - result.initial_energy:18.10f} "
            f"{result.steps:5d} {result.final_fmax:12.6f} {int(result.converged)}"
        )
        if variable_cell:
            volume = getattr(result, "final_volume", None)
            if volume is None:
                volume = cellparams.cell_parameters(result.cell)[-1]
            row += (
                f" {result.initial_volume:14.4f} {volume:14.4f} "
                f"{result.final_cell_force:12.6f} {result.final_pressure:12.6f}"
            )
        lines.append(row + "\n")
    write_atomic(path, "".join(lines))


def write_cell_file(level: Path, results: dict, system: str, say) -> bool:
    """Write nXX/CELL, matching what sod_vasp_cell.sh / sod_gulp_cell.sh produce.

    Rows are positional -- one per configuration in cYY order, with no index
    column -- so a gap would silently shift every later row onto the wrong
    configuration. Skip the file rather than emit a misaligned one.

    Returns False only when the ENSEMBLE itself could not be read, which is a
    hard error: coverage cannot be judged, so any existing CELL is left alone.
    Sparse coverage is an expected outcome and returns True after removing the
    now-stale CELL.
    """
    try:
        expected_count = sodpaths.ensemble_config_count(level / "ENSEMBLE")
    except SodLayoutError as exc:
        print(f"Error: not writing {level.name}/{CELL_FILE}: {exc}.", file=sys.stderr)
        return False
    expected = set(range(1, expected_count + 1))
    available = set(results)
    if available != expected:
        (level / CELL_FILE).unlink(missing_ok=True)
        print(
            f"Warning: not writing {level.name}/{CELL_FILE}: results cover "
            f"{len(available & expected)} of {expected_count} ENSEMBLE configurations, "
            "and CELL rows are positional.",
            file=sys.stderr,
        )
        return True
    cells = [results[index].cell for index in range(1, expected_count + 1)]
    cellparams.write_cell_file(level / CELL_FILE, cells, system)
    columns = cellparams.CELL_COLUMNS[cellparams.normalise_system(system)]
    say(f"  wrote {level.name}/{CELL_FILE} ({system}: {columns})")
    return True


# Level-summary results. Each pairs with the ENERGIES of the run that wrote it,
# so one left behind by a previous, wider run would be read as belonging to this
# one. Per-configuration relaxed structures are deliberately not in this set:
# they are inputs for later work, not a summary of this run.
SUMMARY_FILES = (ENERGIES_FILE, ENTHALPIES_FILE, RELAXATION_TABLE, CELL_FILE)


def planned_result_paths(level: Path, structure_name: str, args: RunOptions) -> list[Path]:
    """Files a run may create, overwrite, or remove for one level."""
    paths = [level / ENERGIES_FILE]
    if args.relax:
        paths.append(level / RELAXATION_TABLE)
        if args.writerelaxed:
            relaxed_name = relaxed_filename(structure_name)
            paths.extend(directory / relaxed_name for _, directory in sodpaths.config_dirs(level))
        if args.lattice:
            paths.append(level / CELL_FILE)
    if args.relaxcell and args.pressure != 0.0:
        paths.append(level / ENTHALPIES_FILE)
    return paths


def stale_result_paths(level: Path, structure_name: str, args: RunOptions) -> list[Path]:
    """Summary files this run will not rewrite, so a leftover would be stale.

    A rerun narrower than the one before it leaves the wider run's summaries
    behind: a single-point rerun does not touch MACE_RELAXATION.dat, a run
    without -lattice does not touch CELL, and a zero-pressure run does not
    touch ENTHALPIES.
    """
    planned = set(planned_result_paths(level, structure_name, args))
    return [level / name for name in SUMMARY_FILES if level / name not in planned]


def plan_resume(levels: list[Path], structure_name: str, ase_format: str,
                options: RunOptions, *, say=None):
    """Which levels can be continued, and which existing files stand in the way.

    Returns ``(resumable, clashes)``: the energies to continue for each level
    that holds results from this same calculation, and every existing result
    file this run would overwrite or leave behind stale.  A non-empty *clashes*
    is what makes the caller refuse the run, and it is worked out for all the
    levels before any of them runs.

    Three cases, in order of how much they allow:

    * a level whose ENERGIES already covers every configuration is finished.
      This run adds nothing to it and therefore invalidates nothing in it: a
      CELL from an earlier ``-lattice`` run was derived from the very relaxed
      structures those energies came from, so a rerun without ``-lattice``
      leaves it exactly as valid as it was.  Nothing here is a clash.  Refusing
      this case made a project fail for having been finished, which is what
      ``sod_mace_run.sh -relax -relaxcell -lattice cub`` followed by
      ``sod_mace_run.sh -relax -relaxcell`` did;
    * a level that is this calculation's but incomplete will have its ENERGIES
      rewritten, so a summary this narrower run does not write would no longer
      match it and is a clash;
    * a level that is not this calculation's at all is the original case: any
      result file that exists is a clash.
    """
    resumable: dict[Path, dict[int, float]] = {}
    complete: set[Path] = set()
    for level in levels:
        found = resumable_energies(level, options, structure_name, ase_format, say=say)
        if found:
            resumable[level] = found
            if covers_level(level, found):
                complete.add(level)

    clashes: list[Path] = []
    for level in levels:
        if level in complete:
            continue
        clashes.extend(p for p in stale_result_paths(level, structure_name, options)
                       if p.is_file())
        if level in resumable:
            # Its energies are this calculation's own, and will be continued
            # rather than overwritten.
            continue
        clashes.extend(p for p in planned_result_paths(level, structure_name, options)
                       if p.is_file())
    return resumable, clashes


def relative_path(path: Path, root: Path) -> str:
    try:
        return str(path.relative_to(root))
    except ValueError:
        return str(path)


def summarise_paths(paths: list[Path], root: Path, limit: int = 8) -> str:
    """Name the paths for an error message, capped so a large level stays readable.

    A level can hold thousands of cYY/ directories, so listing every relaxed
    structure would bury the message it belongs to.
    """
    names = [relative_path(path, root) for path in paths[:limit]]
    remaining = len(paths) - len(names)
    if remaining > 0:
        names.append(f"and {remaining} more")
    return ", ".join(names)



@dataclass
class Flusher:
    """Writes a relaxation's results as they arrive, instead of at the end.

    A level used to be written once, after the relaxer returned for all of it:
    a 4222-configuration level therefore ran for twenty minutes with nothing on
    disk, no way to see progress, and everything lost if the process died.  The
    relaxers already know the moment each configuration finishes -- they drop it
    out of the batch -- so they now report it, and this turns that into files.

    What is written when, and why:

    * **the relaxed structure, immediately.**  One file per configuration,
      written anyway, so writing it early costs nothing at all.
    * **ENERGIES, the relaxation table and ENTHALPIES, on a timer.**  Each is
      rewritten whole, so flushing per configuration would grow as N^2; on a
      timer the cost is set by the clock instead (see ``FLUSH_SECONDS``).  All
      three go together because that is what the resume decision needs: a
      configuration counts as done only when it has an energy, a table row, its
      relaxed structure, and an enthalpy under pressure.  Flushing a subset
      would advertise work that could not be resumed.
    * **CELL, never here.**  Its rows are positional, so a partial one cannot
      be written at all; ``write_cell_file`` handles it once the level is done.

    The point of all three landing together is resumability *inside* a level: a
    run killed at minute eighteen now restarts from its last flush, using the
    same per-configuration resume logic that already existed for whole runs.
    """

    level: Path
    options: RunOptions
    header: str
    structure_name: str
    ase_format: str
    backend: object
    model: object
    record: dict
    resumed_results: dict
    resumed_energies: dict
    resumed_enthalpies: dict
    pressure_ev_a3: float
    relaxed_name: str | None
    by_index: dict
    computed: dict
    total: int
    say: object
    started: float = field(default_factory=time.monotonic)
    last: float = field(default_factory=time.monotonic)

    def finished(self, batch: dict) -> None:
        """Called by the relaxer with whatever has just finished."""
        self.computed.update(batch)
        if self.options.writerelaxed and self.relaxed_name:
            for index, result in batch.items():
                self.backend.write_relaxed(
                    self.by_index[index], result, self.relaxed_name, self.ase_format
                )
        if time.monotonic() - self.last >= FLUSH_SECONDS:
            self.flush()

    def flush(self, final: bool = False) -> None:
        """Write the summary files for everything finished so far."""
        self.last = time.monotonic()
        if not self.computed:
            return
        energies = {**self.resumed_energies,
                    **{index: result.final_energy
                       for index, result in self.computed.items()}}
        write_energies(
            self.level / ENERGIES_FILE, energies, self.header,
            resume=self.record,
        )
        write_relaxation_table(
            self.level / RELAXATION_TABLE,
            {**self.resumed_results, **self.computed},
            self.options.relaxcell,
        )
        if self.options.relaxcell and self.options.pressure != 0.0:
            write_energies(
                self.level / ENTHALPIES_FILE,
                {**self.resumed_enthalpies,
                 **{index: result.final_energy
                    + self.pressure_ev_a3 * cellparams.cell_parameters(result.cell)[-1]
                    for index, result in self.computed.items()}},
                enthalpy_header(self.options, self.backend, self.model),
            )
        if not final:
            self.say(f"  {self.progress()}")

    def progress(self) -> str:
        """One line: how far through, and how much longer at this rate.

        The estimate is withheld until there is enough finished to extrapolate
        from.  Refill precomputes every initial energy and force before the
        first relaxation step, so the first configuration to graduate is
        charged that whole opening phase: extrapolating from it announced
        fourteen minutes for a level that took one.
        """
        elapsed = time.monotonic() - self.started
        count = len(self.computed)
        share = count / self.total if self.total else 1.0
        line = (f"{count}/{self.total} relaxed ({share:.0%}), "
                f"{elapsed / 60:.1f} min elapsed")
        if count >= 4 and share >= 0.05:
            remaining = elapsed * (1 - share) / share
            line += f", ~{remaining / 60:.1f} min left at this rate"
        return line


# ── one level ─────────────────────────────────────────────────────────────────


def process_level(level: Path, structure_name: str, ase_format: str, model, device,
                  options: RunOptions, backend, say,
                  previous: dict[int, float] | None = None) -> LevelRun:
    """Run one level, computing only what is not already done.

    ``previous`` is the energies of an earlier run of this same calculation, or
    None.  What it actually resumes is decided per configuration by
    :func:`resume_level`, because an energy alone is not a finished
    configuration when the run also owes a relaxed structure or a cell.
    """
    run = LevelRun(level=level)
    config_dirs = sodpaths.config_dirs(level)
    if not config_dirs:
        raise SodLayoutError(f"no cYY/ folders found in {level.name}/.")

    record = resume_record(options, structure_name, ase_format, config_dirs)
    configurations, missing = backend.read_configurations(config_dirs, structure_name)
    if not configurations:
        raise SodLayoutError(f"no {structure_name} files found in {level.name}/c*/.")
    run.missing = list(missing)
    say(f"  {len(configurations)} configurations read from {level.name}/c*/{structure_name}")

    done: dict[int, float] = {}
    resumed_results: dict[int, ResumedResult] = {}
    resumed_enthalpies: dict[int, float] = {}
    if previous:
        done, resumed_results, resumed_enthalpies = resume_level(
            level, options, structure_name, ase_format, previous
        )
        incomplete = len(previous) - len(done)
        if done:
            say(f"  resuming {level.name}/{ENERGIES_FILE}: {len(done)} of "
                f"{len(configurations)} configurations already done")
        if incomplete:
            say(f"  {incomplete} configuration(s) in the existing {ENERGIES_FILE} "
                "are incomplete and will be recomputed")

    todo = [item for item in configurations if item.index not in done]
    run.resumed = sorted(done)
    run.computed = sorted(item.index for item in todo)
    if not todo:
        say(f"  nothing left to compute in {level.name}/")
        run.energies = dict(done)
        run.enthalpies = dict(resumed_enthalpies) or None
        # "Nothing to compute" is not "nothing to write". A level finished
        # without -lattice and re-run with it has every cell already -- they
        # were read back from the relaxed structures to decide it was finished
        # -- so writing CELL costs nothing, and not writing it left the option
        # silently doing nothing. Only a *missing* summary is written: an
        # identical rerun still touches no file.
        if options.lattice and not (level / CELL_FILE).is_file():
            run.ok = write_cell_file(level, resumed_results, options.lattice, say) and run.ok
        if len(done) != len(previous or {}):
            # The file holds rows this run cannot account for -- configurations
            # whose directories have gone. Rewrite it as what is actually there.
            write_energies(level / ENERGIES_FILE, run.energies,
                           level_header(options, backend, model, structure_name),
                           resume=record)
        return run

    # The residual case the up-front check cannot see: the level looked
    # finished by row count, so its summaries were not judged stale, but the
    # per-configuration check above found one incomplete after all. The
    # energies are about to be rewritten and a summary this run does not
    # maintain no longer belongs to them. Said rather than deleted: CELL and
    # the relaxation table are derived files, and re-running with the option
    # that writes them is the fix.
    if previous:
        outdated = [path for path in stale_result_paths(level, structure_name, options)
                    if path.is_file()]
        if outdated:
            print(
                f"Warning: {level.name}: recomputing {len(todo)} configuration(s), "
                f"but this run does not write "
                f"{', '.join(path.name for path in outdated)}. "
                "Those are from a wider earlier run and will not match the new "
                "energies; re-run with the option that writes them.",
                file=sys.stderr,
            )

    backend.warm_up(
        configurations,
        model,
        device,
        options.batch,
        backend.DEFAULT_NEIGHBOR_SKIN,
        variable_cell=options.relaxcell,
    )

    header = level_header(options, backend, model, structure_name)
    if options.relax:
        relaxer = backend.relax_refill if options.batchmode == "refill" else backend.relax
        pressure_ev_a3 = options.pressure / backend.GPA_PER_EV_A3
        relaxed_name = relaxed_filename(structure_name) if options.writerelaxed else None
        by_index = {item.index: item for item in todo}
        computed: dict[int, object] = {}
        progress = Flusher(
            level=level, options=options, header=header,
            structure_name=structure_name, ase_format=ase_format,
            backend=backend, model=model, record=record, resumed_results=resumed_results,
            resumed_energies=done, resumed_enthalpies=resumed_enthalpies,
            pressure_ev_a3=pressure_ev_a3, relaxed_name=relaxed_name,
            by_index=by_index, computed=computed, total=len(todo), say=say,
        )
        if options.batchmode == "refill":
            # Refill computes every configuration's initial energy and forces
            # before the first relaxation step, so there is a silent opening
            # phase. Saying so is the difference between "working" and "wedged".
            say(f"  precomputing initial energies and forces for "
                f"{len(todo)} configurations (refill)")
        returned = relaxer(
            todo,
            model,
            device,
            batch_size=options.batch,
            fmax=options.fmax,
            max_steps=options.maxsteps,
            variable_cell=options.relaxcell,
            pressure=pressure_ev_a3,
            on_done=progress.finished,
        )
        # The driver's own dict is the authority; the flusher's copy is what it
        # had seen at the last flush, which is the same thing once the driver
        # has returned.
        computed.update(returned)
        progress.flush(final=True)
        energies = {**done, **{index: result.final_energy
                               for index, result in computed.items()}}
        enthalpies = None
        if options.relaxcell and options.pressure != 0.0:
            enthalpies = {**resumed_enthalpies, **{
                index: result.final_energy
                + pressure_ev_a3 * cellparams.cell_parameters(result.cell)[-1]
                for index, result in computed.items()
            }}
        # The table and CELL describe the level, not this run, so a resumed
        # configuration is written back exactly as the run that computed it
        # recorded it.
        results = {**resumed_results, **computed}
        converged = sum(result.converged for result in results.values())
        say(f"  {converged}/{len(results)} converged (fmax {options.fmax} eV/A)")
        if options.writerelaxed:
            say(f"  wrote {level.name}/c*/{relaxed_name} and {level.name}/{RELAXATION_TABLE}")
        else:
            say(f"  wrote {level.name}/{RELAXATION_TABLE} (no relaxed structures: -writerelaxed no)")
        if options.relaxcell:
            residual = max(abs(result.final_pressure) for result in computed.values())
            say(f"  residual pressure at most {residual:.4f} GPa")
        if options.lattice:
            run.ok = write_cell_file(level, results, options.lattice, say) and run.ok
    else:
        energies = {**done, **backend.single_point(
            todo, model, device, batch_size=options.batch)}
        enthalpies = None

    write_energies(level / ENERGIES_FILE, energies, header,
                   resume=record)
    say(f"  wrote {level.name}/{ENERGIES_FILE} ({len(energies)} energies)")
    if enthalpies is not None:
        write_energies(level / ENTHALPIES_FILE, enthalpies,
                       enthalpy_header(options, backend, model))
        say(f"  wrote {level.name}/{ENTHALPIES_FILE} ({len(enthalpies)} enthalpies)")
    if missing:
        print(
            f"Warning: missing structures for {len(missing)} configuration(s) in {level.name}/.",
            file=sys.stderr,
        )
    run.energies = energies
    run.enthalpies = enthalpies
    return run


def backend_name_of(model) -> str:
    return "cuEq" if getattr(model, "_sod_cueq", False) else "e3nn"


def level_header(options: RunOptions, backend, model, structure_name: str) -> str:
    """The human half of the ENERGIES provenance header.

    It keeps naming the backend and the batching even though the resume record
    below it does not compare them: what a number was computed with is worth
    recording whether or not it decides anything.
    """
    source = options.checkpoint or options.model
    if not options.relax:
        return f"MACE {source}, {backend_name_of(model)}, float32, single-point"
    kind = "variable-cell" if options.relaxcell else "fixed-cell"
    target = f", {options.pressure} GPa" if options.relaxcell else ""
    return (
        f"MACE {source}, {backend_name_of(model)}, float32, "
        f"{kind} relaxation ({options.batchmode} batching, "
        f"fmax {options.fmax} eV/A, max {options.maxsteps} steps{target}), "
        "internal energy E"
    )


def enthalpy_header(options: RunOptions, backend, model) -> str:
    source = options.checkpoint or options.model
    return (
        f"MACE {source}, {backend_name_of(model)}, float32, "
        f"variable-cell relaxation ({options.batchmode} batching, "
        f"fmax {options.fmax} eV/A, max {options.maxsteps} steps, "
        f"{options.pressure} GPa), enthalpy H=E+PV"
    )


# ── the run ───────────────────────────────────────────────────────────────────


def load_model(options: RunOptions, say):
    """Load the MACE model onto the requested device, with cuEq where asked.

    Note what this does *not* do: re-execute the interpreter to put the cu13
    libraries on LD_LIBRARY_PATH.  That is something only a program may do --
    it would take a notebook's kernel with it -- so it lives in
    ``pysod.cli.mace_run`` and a Python caller that needs it sets the variable
    before importing torch.
    """
    try:
        import pysod.mace.backend as mace_backend
    except ImportError as exc:
        raise SodLayoutError(
            f"the MLIP stack is not available in this interpreter ({sys.executable}).\n"
            f"       {exc}\n"
            "       Install torch, ase, mace-torch and nvalchemi-toolkit, or run\n"
            "       sod_mace_run.sh with an interpreter that has them (see pysod/README.md)."
        ) from None

    import torch

    if options.device == "cuda" and not torch.cuda.is_available():
        raise SodLayoutError(
            "-device cuda requested but no CUDA device is visible. Use -device cpu."
        )
    device = torch.device(options.device)

    want_cueq = options.cueq != "off" and options.device == "cuda"
    enable_cueq = want_cueq and mace_backend.cueq_available()
    if options.cueq == "on" and not enable_cueq:
        raise SodLayoutError(
            "-cueq on requested but the cuEquivariance CUDA operations are unavailable.\n"
            "       Install cuequivariance, cuequivariance-torch and the matching ops wheel."
        )

    try:
        model = mace_backend.load_model(
            device,
            model=options.model,
            checkpoint=options.checkpoint,
            enable_cueq=enable_cueq,
            need_forces=options.relax,
            need_stress=options.relaxcell,
        )
    except (FileNotFoundError, RuntimeError) as exc:
        raise SodLayoutError(str(exc)) from None
    model._sod_cueq = enable_cueq

    if options.device == "cuda":
        say(f"GPU: {torch.cuda.get_device_name(device)}")
    say(
        f"Model: {options.checkpoint or options.model} "
        f"({'cuEq' if enable_cueq else 'e3nn'}, float32, cutoff "
        f"{float(model.model_config.neighbor_config.cutoff):.3f} A)"
    )
    return model, device, mace_backend


def evaluate(root, levels=None, *, options: RunOptions | None = None,
             say=print) -> RunResults:
    """Evaluate (and optionally relax) every configuration of the given levels.

    Returns a :class:`RunResults`.  Levels holding results from an earlier run
    of the same calculation are continued rather than refused: see the module
    docstring for what "the same calculation" means and what counts as a
    finished configuration.  ``options.force`` recomputes everything and
    replaces the results, exactly as before.
    """
    import pysod.structures as structures

    options = options or RunOptions()
    root = Path(root)
    levels = sodpaths.levels_of(root, levels)

    structure_name = options.structure or sodpaths.structure_filename(
        sodpaths.read_filer(root / "INSOD")
    )
    # Anything but POSCAR used to fall through to CIF, so -structure CONTCAR was
    # read as a CIF and failed obscurely. Use the shared inference, but keep the
    # old default for a name it cannot place, so no working invocation changes.
    try:
        ase_format = structures.structure_format(structure_name)
    except structures.TrainLocalError:
        print(f"Warning: assuming {structure_name} is a CIF; "
              "rename it or use a recognised name if it is not.", file=sys.stderr)
        ase_format = "cif"

    # Refuse to destroy existing results -- they may be expensive DFT/MLIP data.
    # Decided for every target level up front, so a multi-level run cannot
    # abort half done.
    resumable: dict[Path, dict[int, float]] = {}
    if options.force:
        for level in levels:
            for stale_path in stale_result_paths(level, structure_name, options):
                if stale_path.is_file():
                    stale_path.unlink()
                    say(f"  removed stale {relative_path(stale_path, root)}")
    else:
        resumable, clashes = plan_resume(levels, structure_name, ase_format, options, say=say)
        if clashes:
            plural = "s" if len(clashes) > 1 else ""
            raise SodLayoutError(
                f"{len(clashes)} existing result file{plural}: "
                f"{summarise_paths(clashes, root)}.\n"
                "       Refusing to overwrite or leave stale result files. "
                "Use -force to replace."
            )

    model, device, backend = load_model(options, say)

    results = RunResults(root=root, structure=structure_name,
                         structure_format=ase_format)
    for level in levels:
        say(f"{level.name}/")
        results.levels.append(process_level(
            level, structure_name, ase_format, model, device, options, backend, say,
            previous=resumable.get(level),
        ))
    return results


__all__ = [
    "RunOptions", "RunResults", "LevelRun", "ResumedResult",
    "evaluate", "process_level", "load_model",
    "resume_record", "resumable_energies", "resume_level",
    "read_energies", "read_relaxation_rows",
    "write_energies", "write_relaxation_table", "write_cell_file",
    "planned_result_paths", "stale_result_paths", "relaxed_filename",
    "ENERGIES_FILE", "ENTHALPIES_FILE", "RELAXATION_TABLE", "CELL_FILE",
    "covers_level", "plan_resume",
    "SETTINGS_FILE", "FORMER_SETTINGS_FILES", "RESUME_PREFIX",
]
