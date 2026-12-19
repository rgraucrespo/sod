"""Finding DFT reference data in a SOD tree, and turning it into training data.

Expected layout -- a SOD enumeration whose chosen configurations have been run
through a DFT code::

    SODPROJECT/
        INSOD, SGO
        n04/
            ENSEMBLE
            c001/  vasprun.xml     one relaxation trajectory
            c002/  OUTCAR          ... or this
            c003/  traj.extxyz     ... or any ASE-readable trajectory
            c004/                  nothing yet -- reported, not an error

Every ionic step is training data: a trajectory carries far more force
information than its endpoint alone.

Two rules here are load-bearing, and both were got wrong at least once before
they were measured:

**Split by configuration, never by frame.**  Successive ionic steps of one
relaxation are near-duplicates, so a random frame split leaks the answer into
the held-out set and reports an error several times better than reality.
Splits are stratified by final DFT energy within each ``nXX``, so every split
spans the composition range *and* the configurational energy range.

**An unfinished relaxation's last frame is not a relaxed structure.**  Its
frames are perfectly good training data, but treating its endpoint as a minimum
corrupts the configuration-ranking metric.  Incomplete runs are excluded by
default and, when kept with ``allow_incomplete``, never contribute an endpoint.

Which configurations were calculated is the caller's business: this reads
whatever it finds, optionally narrowed to a ``CONFSELECT`` list from
``sod_mace_confselect.sh``.

Degeneracies are deliberately not read.  They matter for thermodynamic
averaging, which stays on the Fortran side (``statsod``); each configuration is
one distinct structure and enters the loss once.  ``ENSEMBLE`` is consulted only
for a configuration *count*, so ``scan`` can say how much of a level is done.

Only numpy and ASE are needed to discover and read a tree.  The Zarr writers
below additionally need ``nvalchemi-toolkit``, and import it lazily so that
``sod_mace_finetune.sh scan`` runs on a laptop with neither GPU nor ALCHEMI.
"""

from __future__ import annotations

import json
import shutil
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.io import read

import pysod.paths as sodpaths
from pysod.paths import SodLayoutError

from .frames import DEFAULT_SAMPLE, max_displacement, select_frames

# DFT outputs in preference order.  vasprun.xml carries stress reliably and is
# five times smaller than OUTCAR; OUTCAR is kept because a parallel "fake NEB"
# job (VASP IMAGES with SPRING=0) writes one per image but only a single
# vasprun.xml for the whole calculation.
VASP_OUTPUTS = ("vasprun.xml", "OUTCAR")

# Any ASE-readable trajectory, for reference data that did not come from VASP.
# Deliberately suffix-based: it must never pick up the *input* structures
# genersod wrote (configuration.cif, POSCAR).
TRAJECTORY_SUFFIXES = (".extxyz", ".traj", ".xyz")

# Markers that a run reached its own end rather than being cut short.
COMPLETION_MARKERS = {
    "vasprun.xml": ("</modeling>",),
    "OUTCAR": ("General timing and accounting", "Total CPU time used"),
}

# The heuristic behind the relaxation-path warning in scan(): a relaxation
# genuinely started from an ideal enumerated geometry begins well above this.
SEEDED_FMAX_THRESHOLD = 0.5


@dataclass(frozen=True)
class Configuration:
    """One nXX/cYY directory carrying DFT output."""

    level: str
    index: int
    name: str
    path: Path
    source: str          # the filename that was found
    complete: bool = True

    @property
    def rel(self) -> str:
        return f"{self.level}/{self.name}"


@dataclass
class SODTree:
    """What a scan of the tree found, including what it did not find."""

    root: Path
    configurations: list[Configuration] = field(default_factory=list)
    # cYY directories with no usable DFT output, by level, with the reason
    missing: dict[str, list[str]] = field(default_factory=dict)
    # configuration count from each level's ENSEMBLE, where one exists
    enumerated: dict[str, int] = field(default_factory=dict)

    @property
    def levels(self) -> list[str]:
        return sorted({c.level for c in self.configurations} | set(self.missing))

    def by_level(self, level: str) -> list[Configuration]:
        return [c for c in self.configurations if c.level == level]

    @property
    def incomplete(self) -> list[Configuration]:
        return [c for c in self.configurations if not c.complete]


def is_complete(path: Path, source: str, tail_bytes: int = 4096) -> bool:
    """Cheap tail probe for a normally-terminated calculation.

    A configuration still running, or one that died mid-relaxation, leaves a
    parseable but truncated file whose last ionic step is not a relaxed
    structure.  A trajectory file has no such marker, so it is taken at face
    value -- whoever wrote it decided what it contains.
    """
    markers = COMPLETION_MARKERS.get(source)
    if markers is None:
        return True
    handle = Path(path) / source
    try:
        size = handle.stat().st_size
        if size == 0:
            return False
        with handle.open("rb") as stream:
            stream.seek(max(0, size - tail_bytes))
            tail = stream.read().decode("utf-8", errors="ignore")
    except OSError:
        return False
    return any(marker in tail for marker in markers)


def find_source(directory: Path, requested: str | None = None) -> str | None:
    """Which file in a cYY/ holds the reference trajectory."""
    if requested:
        return requested if (directory / requested).is_file() else None
    for name in VASP_OUTPUTS:
        if (directory / name).is_file():
            return name
    candidates = sorted(
        item.name for item in directory.iterdir()
        if item.is_file() and item.suffix.lower() in TRAJECTORY_SUFFIXES
    )
    return candidates[0] if candidates else None


def read_config_list(path: Path | str) -> set[str]:
    """Read a CONFSELECT file (or any list of ``nXX/cYY`` entries).

    The format is exactly what ``sod_mace_confselect.sh`` writes, and exactly
    what its own ``-include-file`` accepts: one entry per line, ``#`` comments
    ignored.  Selecting the configurations to calculate and restricting the
    fine-tune to them is then the same file, unedited.
    """
    handle = Path(path)
    if not handle.is_file():
        raise SodLayoutError(f"-configs file not found: {handle}")
    wanted = {
        line.split("#", 1)[0].strip()
        for line in handle.read_text().splitlines()
        if line.split("#", 1)[0].strip()
    }
    bad = sorted(entry for entry in wanted if "/" not in entry)
    if bad:
        raise SodLayoutError(
            f"{handle}: expected nXX/cYY entries, found {', '.join(bad[:3])}"
        )
    return wanted


def config_key(rel: str) -> tuple[str, int | str]:
    """``"n04/c007"`` -> ``("n04", 7)``, so zero padding cannot cause a miss.

    The padding of ``cYY`` depends on the configuration count, and a list may
    have been written when the level was a different size, or typed by hand from
    the bare indices ``sod_gener.sh -choose`` takes.  Matching on the parsed
    integer makes all of those agree.  A name whose digits do not parse is kept
    as written, so it is reported rather than silently dropped.
    """
    level, _, name = rel.partition("/")
    digits = name[1:]
    if name.startswith("c") and digits.isdigit():
        return level, int(digits, 10)
    return level, name


def discover(root: Path, levels: list[Path], *, source: str | None = None,
             configs: set[str] | None = None,
             allow_incomplete: bool = False) -> SODTree:
    """Every configuration under the selected levels that carries DFT output.

    A SOD enumeration routinely holds far more cYY directories than finished
    calculations -- that is the normal state of a tree whose configurations were
    chosen by ``sod_mace_confselect.sh`` -- so the ones without output are
    recorded in ``SODTree.missing`` rather than being an error.
    """
    tree = SODTree(root=Path(root))
    wanted = {config_key(rel) for rel in configs} if configs is not None else None
    for level in levels:
        ensemble = level / "ENSEMBLE"
        if ensemble.is_file():
            try:
                tree.enumerated[level.name] = sodpaths.ensemble_config_count(ensemble)
            except SodLayoutError:
                pass                    # a v2 ENSEMBLE: no count, no coverage line
        for index, directory in sodpaths.config_dirs(level):
            rel = f"{level.name}/{directory.name}"
            if wanted is not None and (level.name, index) not in wanted:
                continue
            found = find_source(directory, source)
            if found is None:
                tree.missing.setdefault(level.name, []).append(directory.name)
                continue
            complete = is_complete(directory, found)
            if not complete and not allow_incomplete:
                tree.missing.setdefault(level.name, []).append(
                    f"{directory.name} (did not finish)")
                continue
            tree.configurations.append(Configuration(
                level=level.name, index=index, name=directory.name,
                path=directory, source=found, complete=complete))
    if configs is not None:
        seen = {config_key(c.rel) for c in tree.configurations}
        seen |= {config_key(f"{level}/{name.split()[0]}")
                 for level, names in tree.missing.items() for name in names}
        for rel in sorted(configs, key=config_key):
            if config_key(rel) in seen:
                continue
            level, _, name = rel.partition("/")
            tree.missing.setdefault(level, []).append(f"{name} (not in the tree)")
    return tree


def load_frames(config: Configuration, sample: str = DEFAULT_SAMPLE) -> list[Atoms]:
    """Read one trajectory, with energy, forces and stress attached to each frame.

    ``AtomicData.from_atoms`` reads ``info``/``arrays`` and never the attached
    calculator, so the labels are copied across explicitly.  Frames whose stress
    is unavailable keep their energy and forces; frames with no energy at all
    (an unconverged electronic step, a truncated write) are dropped.
    """
    try:
        frames = read(config.path / config.source, index=":")
    except Exception:
        return []                       # truncated, corrupt, or mid-write
    if isinstance(frames, Atoms):
        frames = [frames]
    kept = [frames[i] for i in select_frames(frames, sample)]

    out: list[Atoms] = []
    for atoms in kept:
        try:
            atoms.info["energy"] = atoms.get_potential_energy()
            atoms.arrays["forces"] = atoms.get_forces()
        except Exception:
            continue
        try:
            atoms.info["stress"] = atoms.get_stress()
        except Exception:
            pass
        out.append(atoms)
    return out


def trajectory_span(frames: list[Atoms]) -> dict[str, float]:
    """How much of a relaxation path a trajectory actually covers.

    A DFT relaxation started from the ideal (parent) configuration begins far
    from the minimum and sweeps a wide range of forces.  One started from a
    geometry that some potential has already relaxed begins close to the
    minimum and covers only a sliver of that path -- which leaves the early part
    of any subsequent MLIP relaxation outside the training distribution, and
    makes the reference set partly a function of the model used to seed it.
    """
    from .frames import fmax_of

    if not frames:
        return {}
    return {
        "initial_fmax": fmax_of(frames[0]),
        "final_fmax": fmax_of(frames[-1]),
        "displacement": max_displacement(frames[0], frames[-1]) if len(frames) > 1 else 0.0,
    }


def summarise(tree: SODTree) -> str:
    """The text ``scan`` prints: what is there, and what is not."""
    missing = sum(len(names) for names in tree.missing.values())
    lines = [
        f"{tree.root}",
        f"  {len(tree.configurations)} configuration(s) with usable DFT "
        f"in {len(tree.levels)} level(s)",
    ]
    if missing:
        lines.append(f"  {missing} configuration director(ies) without usable DFT "
                     "(no output, or did not finish) -- excluded")
    for level in tree.levels:
        configs = tree.by_level(level)
        sources = Counter(c.source for c in configs)
        detail = ", ".join(f"{n}x {s}" for s, n in sources.items()) or "none"
        extra = ""
        total = tree.enumerated.get(level)
        if total:
            extra += f" of {total} enumerated"
        gone = len(tree.missing.get(level, []))
        if gone:
            extra += f", {gone} without DFT"
        unfinished = sum(1 for c in configs if not c.complete)
        if unfinished:
            extra += (f", {unfinished} unfinished (kept; endpoint not treated "
                      "as relaxed)")
        lines.append(f"    {level}: {len(configs):4d} usable{extra} ({detail})")
    return "\n".join(lines)


# ── training data ─────────────────────────────────────────────────────────────
#
# Everything below needs nvalchemi-toolkit, imported inside the functions so
# that discovery and scanning stay on the smaller stack.


def parse_tree(tree: SODTree, sample: str = DEFAULT_SAMPLE,
               say=print) -> dict:
    """Read every configuration once; returns frames, labels and compositions.

    Configurations whose output cannot be parsed are skipped and listed rather
    than aborting the build: in a tree with jobs still running, some files will
    always be unreadable.
    """
    import torch
    from nvalchemi.data import AtomicData

    data: dict[str, list] = {}
    meta: dict[str, dict] = {}
    skipped: list[str] = []
    total = len(tree.configurations)
    for position, config in enumerate(tree.configurations, start=1):
        frames = load_frames(config, sample=sample)
        if not frames:
            skipped.append(config.rel)
            say(f"  [{position:4d}/{total}] {config.rel}: no usable frames, skipped")
            continue
        data[config.rel] = [AtomicData.from_atoms(a, dtype=torch.float32) for a in frames]
        counts = Counter(int(z) for z in frames[-1].get_atomic_numbers())
        meta[config.rel] = {
            "level": config.level,
            "name": config.name,
            "path": str(config.path),
            "source": config.source,
            "n_frames": len(frames),
            "n_atoms": len(frames[-1]),
            "composition": {str(z): n for z, n in sorted(counts.items())},
            "final_energy": float(frames[-1].info["energy"]),
            "has_stress": bool("stress" in frames[-1].info),
            # an unfinished relaxation's last frame is not a minimum, so it must
            # never be used as the "relaxed geometry" of the ranking metric
            "complete": bool(config.complete),
        }
        if position % 10 == 0 or position == total:
            say(f"  read {position}/{total} configurations")
    if skipped:
        say(f"  {len(skipped)} configuration(s) unreadable and skipped")
    kept = sum(m["n_frames"] for m in meta.values())
    say(f"  {len(meta)} configurations, {kept} frames kept (sampling: {sample})")
    return {"data": data, "meta": meta, "skipped": skipped, "sample": sample}


def stratified_folds(meta: dict[str, dict], k: int, seed: int = 0) -> dict[str, int]:
    """Assign every configuration a fold, stratified by energy within its level.

    Every configuration lands in exactly one fold, so k-fold scoring gives each
    one a prediction from a model that never saw it.
    """
    if k < 2:
        raise ValueError("k-fold needs at least 2 folds")
    rng = np.random.default_rng(seed)
    fold_of: dict[str, int] = {}
    for level in sorted({m["level"] for m in meta.values()}):
        keys = [c for c, m in meta.items() if m["level"] == level]
        keys.sort(key=lambda c: meta[c]["final_energy"])
        offset = int(rng.integers(0, k))            # decorrelate the levels
        for position, key in enumerate(keys):
            fold_of[key] = (position + offset) % k
    return fold_of


def holdout(meta: dict[str, dict], fraction: float, seed: int = 0) -> dict[str, str]:
    """Stratified train/test split, at the configuration level."""
    k = max(2, int(round(1.0 / max(fraction, 1e-9))))
    return {c: ("test" if f == 0 else "train")
            for c, f in stratified_folds(meta, k, seed).items()}


def write_split(out_dir: Path, parsed: dict, split_of: dict[str, str],
                say=print) -> dict:
    """One Zarr store per split, plus a manifest describing every frame.

    The manifest's third column marks a genuine relaxed endpoint.  It is never
    true for a calculation that did not finish, which is what keeps an
    unfinished run's last frame out of the ranking metric.
    """
    from nvalchemi.data.datapipes import AtomicDataZarrWriter

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    data, meta = parsed["data"], parsed["meta"]
    manifest: dict[str, list] = {}
    for split in sorted(set(split_of.values())):
        keys = sorted(c for c in split_of if split_of[c] == split and c in data)
        payload, index = [], []
        for key in keys:
            frames = data[key]
            relaxed = meta[key].get("complete", True)
            for position, item in enumerate(frames):
                payload.append(item)
                index.append([key, position,
                              bool(position == len(frames) - 1 and relaxed)])
        store = out_dir / f"{split}.zarr"
        if store.exists():
            shutil.rmtree(store)
        AtomicDataZarrWriter(str(store)).write(payload)
        manifest[split] = index
        say(f"  wrote {store.name}: {len(payload)} frames "
            f"from {len(keys)} configurations")

    info = {"config_split": split_of, "frame_index": manifest, "meta": meta}
    (out_dir / "split.json").write_text(json.dumps(info, indent=1))
    return info
