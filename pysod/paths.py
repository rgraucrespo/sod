"""SOD directory conventions.

Python port of the discovery helpers in ``bin/sod_common.sh``.  The rules must
stay in step with that file: a SODPROJECT is a directory holding both INSOD and
SGO, level directories are ``nXX`` (``n04``, ``n02_02``, ``n001_001``), and
configuration directories are ``cYY`` with a *dynamic* zero padding chosen by
genersod from the configuration count.
"""

from __future__ import annotations

import re
from pathlib import Path

# Mirrors sod_find_enclosing_level_name in bin/sod_common.sh.
LEVEL_RE = re.compile(r"^n[0-9]+(_[0-9]+)*$")

# Per-configuration structure file written by genersod for each FILER value.
# Only the ASE-readable ones are usable as MLIP input.
FILER_STRUCTURE_FILES = {
    0: "configuration.cif",
    11: "POSCAR",
}

# ASE format name for each supported structure file, so writers do not have to
# guess from a suffix (POSCAR has none).
FILER_ASE_FORMAT = {
    0: "cif",
    11: "vasp",
}

FILER_DESCRIPTIONS = {
    -1: "no calculation files",
    0: "CIF",
    1: "GULP",
    2: "LAMMPS",
    11: "VASP",
    12: "CASTEP",
    13: "QE",
}


class SodLayoutError(Exception):
    """Raised when the on-disk layout does not match SOD's conventions."""


def find_project_root(start: Path | str = ".") -> Path:
    """Walk upward until a directory contains both INSOD and SGO."""
    directory = Path(start).resolve()
    for candidate in (directory, *directory.parents):
        if (candidate / "INSOD").is_file() and (candidate / "SGO").is_file():
            return candidate
    raise SodLayoutError(
        f"could not locate SODPROJECT/ from {directory}.\n"
        "       Searched upward for a directory containing INSOD and SGO."
    )


def find_level_name(root: Path, start: Path | str = ".") -> str | None:
    """Return the enclosing ``nXX`` directory name, or None if at the root."""
    root = Path(root).resolve()
    directory = Path(start).resolve()
    while directory != root and directory != directory.parent:
        if LEVEL_RE.match(directory.name):
            return directory.name
        directory = directory.parent
    return None


def level_dirs(root: Path) -> list[Path]:
    """All ``nXX`` level directories directly under a SODPROJECT, sorted."""
    return sorted(
        (path for path in root.glob("n*") if path.is_dir() and LEVEL_RE.match(path.name)),
        key=lambda path: path.name,
    )


def level_dir_by_number(root: Path, level: int) -> Path | None:
    """The ``nXX`` directory for substitution count *level*, whatever its padding.

    Mirrors ``sod_level_dir_by_number`` in ``bin/sod_common.sh``: match
    ``n`` followed by digits, compare the value rather than the spelling, so
    ``n04`` and ``n4`` are the same level.  Multi-target names like ``n02_02``
    do not name a single substitution count and are skipped.
    """
    for candidate in sorted(Path(root).iterdir()):
        if not candidate.is_dir():
            continue
        match = re.fullmatch(r"n0*([0-9]+)", candidate.name)
        if match and int(match.group(1)) == level:
            return candidate
    return None


def config_dirs(level_dir: Path) -> list[tuple[int, Path]]:
    """Return ``(m, directory)`` pairs for every ``cYY`` configuration directory.

    The zero padding of ``cYY`` depends on the configuration count (71 configs
    give ``c01``, 8043 give ``c0001``), so the index is recovered by a base-10
    integer parse -- the Python equivalent of ``$((10#${name#c}))``.  Entries
    such as the generated ``cSGO`` file are skipped by the digit test.
    """
    pairs = [
        (int(path.name[1:], 10), path)
        for path in level_dir.glob("c*")
        if path.is_dir() and path.name[1:].isdigit()
    ]
    return sorted(pairs, key=lambda pair: pair[0])


def ensemble_config_count(path: Path) -> int:
    """Return the configuration count from the first line of a v3 ENSEMBLE.

    Line 1 is ``<type> ensemble[ (T K)]: N configurations; ...``, so the count
    is the integer token immediately before ``configurations``.  Version 2
    files are not accepted -- their count is a bare integer on a later line,
    which cannot be told apart from a data row.
    """
    path = Path(path)
    if not path.is_file():
        raise SodLayoutError(f"ENSEMBLE file not found: {path}")
    header = next(
        (line for line in path.read_text().splitlines() if line.strip()), ""
    )
    words = header.split()
    if words and not words[0].startswith("#"):
        for position, word in enumerate(words[1:], start=1):
            if word.rstrip(";:") == "configurations" and words[position - 1].isdigit():
                count = int(words[position - 1])
                if count >= 1:
                    return count
    raise SodLayoutError(
        f"{path} is not a version 3 ENSEMBLE. Expected a first line such as "
        "'Enumerated ensemble: 71 configurations; sum_degeneracies = 4096'. "
        "Version 2 ENSEMBLE files are no longer supported; regenerate the level "
        "with sod_comb.sh or sod_random.sh"
    )


def read_filer(insod_path: Path) -> int:
    """FILER is the last non-blank, non-comment line of INSOD."""
    insod_path = Path(insod_path)
    if not insod_path.is_file():
        raise SodLayoutError(f"INSOD file not found: {insod_path}")
    last = ""
    for raw in insod_path.read_text().splitlines():
        line = raw.strip()
        if line and not line.startswith("#"):
            last = line
    if not last:
        raise SodLayoutError(f"could not locate FILER line in {insod_path}")
    try:
        return int(last)
    except ValueError as exc:
        raise SodLayoutError(
            f"could not parse FILER from INSOD tail line: {last}"
        ) from exc


def structure_filename(filer: int) -> str:
    """Map a FILER value to the per-configuration structure file to read."""
    try:
        return FILER_STRUCTURE_FILES[filer]
    except KeyError:
        description = FILER_DESCRIPTIONS.get(filer, "unknown")
        supported = ", ".join(
            f"{value} ({FILER_DESCRIPTIONS[value]})" for value in sorted(FILER_STRUCTURE_FILES)
        )
        raise SodLayoutError(
            f"FILER {filer} ({description}) does not produce an ASE-readable structure file.\n"
            f"       Supported: {supported}.\n"
            "       Use -structure NAME to point at a structure file explicitly."
        ) from None


def prepare_run_dir(out: Path, force: bool, markers: tuple[str, ...]) -> None:
    """Refuse to clobber, and never delete something that is not one of ours.

    ``force`` is allowed to replace a previous run directory, but only after
    recognising it as one: a mistyped ``-out`` must not be able to remove an
    unrelated tree.  ``markers`` are paths relative to ``out`` whose presence
    identifies it -- ``model/bundle.json`` for a trainlocal run, ``config.json``
    for a fine-tuning run.  An empty directory is always acceptable.
    """
    import shutil

    out = Path(out)
    if not out.exists():
        return
    if not out.is_dir():
        raise SodLayoutError(f"-out {out} exists and is not a directory.")
    if not any(out.iterdir()):
        return
    if not force:
        raise SodLayoutError(
            f"-out {out} already exists and is not empty.\n"
            "       Refusing to overwrite an earlier run. Use -force to replace it."
        )
    if not any((out / name).is_file() for name in markers):
        raise SodLayoutError(
            f"-out {out} is not empty and does not look like a run directory\n"
            f"       (none of: {', '.join(markers)}). Refusing to delete it even "
            "with -force.\n       Choose another -out."
        )
    shutil.rmtree(out)


def levels_of(root: Path, levels=None) -> list[Path]:
    """Normalise a level selection: ``None`` means every ``nXX/`` in the project.

    The counterpart of the cwd-aware resolution the command lines do: a Python
    caller names the levels it wants, or names none and gets them all.
    """
    root = Path(root)
    if levels is None:
        found = level_dirs(root)
        if not found:
            raise SodLayoutError(f"no nXX/ folders found in {root}")
        return found
    if isinstance(levels, (str, Path)):
        levels = [levels]
    resolved = []
    for level in levels:
        candidate = Path(level)
        directory = candidate if candidate.is_absolute() else root / candidate
        if not directory.is_dir():
            raise SodLayoutError(f"level directory not found: {directory}")
        resolved.append(directory)
    return resolved


# ── resuming a run ────────────────────────────────────────────────────────────
#
# A workflow with DFT in the middle is run, abandoned for a week and resumed, so
# a tool that has already done the work reports that rather than repeating it or
# refusing.  That is only safe when "already done" means *this* run and not
# merely *a* run, which is what a signature is for: each run records the
# arguments its results depend on, and a later call compares its own against
# them.  The rule is here rather than in one tool because every resumable tool
# needs the same one, and a second implementation is a second thing to keep
# correct.

SIGNATURE_VERSION = 1


def signature_of(root, levels, **arguments) -> dict:
    """The arguments a run's results depend on, to record in its manifest.

    What to leave out is a judgement each tool makes, and the two worth naming
    are the ones the MACE tools share.  ``device`` stays out because cuda and
    cpu differ in the last bits of a float rather than in what was asked, and
    the digest of a resolved foundation model stays out because checking it
    would mean downloading a model in order to decide not to use it.  Both are
    recorded in the run's own metadata, where provenance belongs.
    """
    return {
        "version": SIGNATURE_VERSION,
        "root": str(Path(root).resolve()),
        "levels": sorted(Path(level).name for level in levels),
        **{key: value for key, value in sorted(arguments.items())},
    }


def signature_diff(recorded: dict, wanted: dict) -> list[str]:
    """Which signature entries disagree, worded for a refusal message."""
    keys = sorted(set(recorded) | set(wanted))
    return [
        f"{key}: the run used {recorded.get(key, '(not recorded)')!r}, "
        f"this call asks for {wanted.get(key, '(not given)')!r}"
        for key in keys
        if recorded.get(key) != wanted.get(key)
    ]


def check_reusable(where, recorded, wanted: dict, *, option: str = "-out") -> None:
    """Raise unless a finished run's signature means it *is* the wanted run.

    ``recorded`` is the ``run_signature`` a previous run wrote, or None when it
    wrote none -- which an older version of a tool would not have, and which
    cannot be compared, so it is left alone rather than reused on a guess.
    """
    if recorded is None:
        raise SodLayoutError(
            f"{option} {where} already exists and holds a result from an earlier "
            f"version of this tool,\n"
            f"       which recorded no run_signature, so it cannot be compared "
            f"with this call.\n"
            f"       Use -force to replace it, or choose another {option}."
        )
    differences = signature_diff(recorded, wanted)
    if differences:
        shown = "\n".join(f"         {line}" for line in differences[:6])
        more = (f"\n         and {len(differences) - 6} more"
                if len(differences) > 6 else "")
        raise SodLayoutError(
            f"{option} {where} already exists and holds a different run:\n"
            f"{shown}{more}\n"
            f"       Use -force to replace it, or choose another {option}."
        )
