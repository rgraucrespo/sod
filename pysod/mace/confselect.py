#!/usr/bin/env python3
"""Choose which SOD configurations are worth calculating.

An enumerated ensemble is usually far larger than the number of expensive
calculations anyone can afford.  This picks the subset to spend them on, using
the frozen descriptors of a pretrained MACE model -- which cost no DFT, so the
choice can be made before committing to any of it.

It does not know or care what you are going to calculate.  Selecting
configurations for DFT NMR shifts, for core-level binding energies, or for
energies and forces to fine-tune a potential with, is the same problem: cover
the atomic environments the ensemble contains with as few calculations as
possible.

:func:`select` is the tool, and it is importable: it takes arguments and returns
a :class:`Selection`, so a notebook can run it without synthesising a command
line.  ``pysod.cli.mace_confselect`` is the command-line skin over it, and
``sod_mace_confselect.sh`` is how a user runs it.

    from pysod.mace import confselect
    chosen = confselect.select(project, fraction=0.10, include=["endmembers"])
    chosen.configurations            # nXX/cYY, in level and index order
    chosen.indices_by_level()        # what to pass to sod_gener.sh -choose

It writes the chosen configurations and a manifest beside them, and never writes
into the configuration directories themselves.  Like the other resumable tools
it reports an identical rerun as already done rather than repeating it; see
``pysod.paths.signature_of`` for the rule and what is deliberately outside it.

Needs numpy, torch, ase and mace-torch -- but not nvalchemi-toolkit; see
pysod/README.md.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

import pysod.paths as sodpaths
from pysod.paths import SodLayoutError

ALL_ELEMENTS = "all"

SELECTION_FILE = "CONFSELECT"
MANIFEST_FILE = "confselect_manifest.json"
DEFAULT_MODEL = "medium-0b2"

signature_of = sodpaths.signature_of


@dataclass
class Selection:
    """The configurations chosen, and what choosing them cost and covered."""

    root: Path
    levels: list[str]
    configurations: list[str]
    candidates: int
    strategy: str
    seed: int
    structure: str
    structure_format: str
    elements: list[str] | None = None
    included: list[str] = field(default_factory=list)
    budget_cap: int = 0
    coverage_target: float | None = None
    coverage_reached: float | None = None
    curve: list = field(default_factory=list)
    descriptor_atoms: int = 0
    descriptor_dim: int = 0
    per_level: dict = field(default_factory=dict)
    out: Path | None = None
    manifest: Path | None = None
    reused: bool = False

    def indices_by_level(self) -> dict[str, list[int]]:
        """The 1-based configuration indices per level, for ``sod_gener.sh -choose``.

        ``genersod`` chooses within one level, so a multi-level selection is one
        command per level rather than one command.
        """
        by_level: dict[str, list[int]] = {}
        for rel in self.configurations:
            level, index = rel.split("/c", 1)
            by_level.setdefault(level, []).append(int(index, 10))
        return {level: sorted(values) for level, values in sorted(by_level.items())}


# ── inputs ────────────────────────────────────────────────────────────────────


def parse_elements(value):
    """``elements`` into the set of symbols to cover, or None for every atom.

    Both separators are accepted -- ``-elements Li,O`` and ``-elements Li O``
    mean the same thing -- because both are natural to type and, with only one
    of them allowed, the other fails a long way from the cause: a stray ``O``
    lands on the positional level argument and the error talks about a missing
    directory.

    ``all`` is spelled out rather than left implicit, so that a command says
    what it covers instead of saying it by omission.
    """
    from ase.data import chemical_symbols

    if value is None:
        return None
    tokens = value if isinstance(value, (list, tuple, set)) else [value]
    names = [part.strip() for token in tokens
             for part in str(token).split(",") if part.strip()]
    if not names:
        return None
    if any(name.lower() == ALL_ELEMENTS for name in names):
        if len(names) > 1:
            raise ValueError(
                f"-elements {' '.join(names)}: '{ALL_ELEMENTS}' already means "
                "every element; name elements or say all, not both."
            )
        return None

    known = set(chemical_symbols)
    unknown = [name for name in names if name not in known]
    if unknown:
        hint = ""
        if any(sodpaths.LEVEL_RE.match(name) for name in unknown):
            # -elements takes several values, so a level typed after it is eaten
            # as one of them.  Say so: the alternative is a puzzling error later.
            hint = ("\n       A level name goes before the options: "
                    "sod_mace_confselect.sh n04 -elements Li")
        raise ValueError(
            f"-elements: {', '.join(unknown)} "
            f"{'is not a chemical element symbol' if len(unknown) == 1 else 'are not chemical element symbols'}"
            f". Use symbols such as Li, Sn, or '{ALL_ELEMENTS}' for every atom.{hint}"
        )
    return set(names)


def include_tokens(include=None, include_file=None) -> list[str]:
    """The raw ``include`` tokens, from the argument and from a file.

    Kept separate from :func:`expand_include` because the tokens can be read
    before any descriptor work, which is what lets them go into the run
    signature: whether an identical rerun is identical depends on them.
    """
    tokens: list[str] = []
    if include:
        raw = include if isinstance(include, str) else ",".join(str(t) for t in include)
        tokens += [t.strip() for t in raw.split(",") if t.strip()]
    if include_file:
        path = Path(include_file)
        if not path.is_file():
            raise SodLayoutError(f"-include-file not found: {path}")
        tokens += [
            line.split("#", 1)[0].strip()
            for line in path.read_text().splitlines()
            if line.split("#", 1)[0].strip()
        ]
    return tokens


def read_degeneracies(levels, name_of) -> dict:
    """Configuration degeneracies from the ENSEMBLE files, keyed by directory name.

    The cYY zero padding varies with the configuration count, so the ENSEMBLE's
    integer index has to be mapped back to the directory that exists on disk.
    """
    degeneracy = {}
    for level in levels:
        ensemble = level / "ENSEMBLE"
        if not ensemble.is_file():
            continue
        for line in ensemble.read_text().splitlines():
            parts = line.split()
            if len(parts) >= 2 and parts[0].isdigit() and parts[1].isdigit():
                rel = name_of.get((level.name, int(parts[0])))
                if rel is not None:
                    degeneracy[rel] = int(parts[1])
    return degeneracy


def expand_include(tokens, ensemble) -> set:
    """Turn include tokens into configuration names.

    A token is a configuration (``n04/c07``), a whole level (``n04``), or the
    word ``endmembers`` for the lowest and highest compositions.  Endmembers are
    the usual reason to force something: they are one configuration each, so
    including them is nearly free, and leaving them out makes any model
    extrapolate to a composition it has never seen.  Anything more than that --
    the next compositions in from each end, say -- is asked for by name, because
    how much budget "the outermost few levels" consumes depends entirely on the
    ensemble.
    """
    from pysod.structures import TrainLocalError

    chosen: set[str] = set()
    for token in tokens:
        if token == "endmembers":
            levels = ensemble.endmember_levels()
            chosen |= {c for c in ensemble.configs if ensemble.level_of[c] in levels}
        elif "/" in token:
            chosen.add(token)
        else:
            members = {c for c in ensemble.configs if ensemble.level_of[c] == token}
            if not members:
                raise TrainLocalError(
                    f"-include {token}: no such level among the candidates"
                )
            chosen |= members
    return chosen


# ── resuming ──────────────────────────────────────────────────────────────────


def completed_selection(out) -> dict | None:
    """The manifest of a finished selection written to ``out``, or None.

    The manifest sits beside the selection file rather than in the working
    directory, so that the pair can be found together afterwards -- including by
    this check.
    """
    out = Path(out)
    manifest = out.parent / MANIFEST_FILE
    if not (out.is_file() and manifest.is_file()):
        return None
    try:
        return json.loads(manifest.read_text())
    except (OSError, json.JSONDecodeError):
        return None


def _selection_from_manifest(out: Path, manifest: dict, curve_path) -> Selection:
    """Rebuild the :class:`Selection` of a finished run from what it wrote."""
    curve = []
    if curve_path and Path(curve_path).is_file():
        for line in Path(curve_path).read_text().splitlines():
            if line.startswith("#") or not line.split():
                continue
            count, value = line.split()[:2]
            curve.append((int(count), float(value)))
    return Selection(
        root=Path(manifest.get("root", ".")),
        levels=list(manifest.get("levels", [])),
        configurations=list(manifest.get("selected", [])),
        candidates=int(manifest.get("candidates", 0)),
        strategy=manifest.get("strategy", ""),
        seed=int(manifest.get("seed", 0)),
        structure=manifest.get("structure", {}).get("filename", ""),
        structure_format=manifest.get("structure", {}).get("format", ""),
        elements=manifest.get("elements"),
        included=list(manifest.get("included", [])),
        budget_cap=int(manifest.get("budget_cap", 0)),
        coverage_target=manifest.get("coverage_target"),
        coverage_reached=manifest.get("coverage_reached"),
        curve=curve,
        descriptor_atoms=int(manifest.get("descriptor_atoms", 0)),
        descriptor_dim=int(manifest.get("descriptor_dim", 0)),
        per_level=manifest.get("per_level", {}),
        out=Path(out), manifest=Path(out).parent / MANIFEST_FILE,
        reused=True,
    )


# ── select ────────────────────────────────────────────────────────────────────


def select(root, levels=None, *, n: int | None = None,
           fraction: float | None = None, strategy: str | None = None,
           seed: int = 42, include=None, include_file=None, elements=None,
           structure: str | None = None, structure_format: str | None = None,
           coverage: float | None = None, curve=None, out=SELECTION_FILE,
           cache=None, model: str = DEFAULT_MODEL, checkpoint: str | None = None,
           device: str = "auto", force: bool = False, say=print) -> Selection:
    """Choose configurations to calculate, and write the selection and manifest.

    Exactly one of ``n`` and ``fraction`` sets the budget.  ``coverage`` turns
    the budget into a cap: the selection stops at that fraction of achievable
    coverage or at the budget, whichever comes first.

    Returns a :class:`Selection`.  An identical rerun -- same project, levels,
    budget, strategy, seed, elements and include list -- is reported as already
    done and the existing selection is returned with ``reused=True``; changing
    any of those is a different selection and is refused unless ``force``.
    ``cache`` is the other half of not paying twice: it stores the descriptors,
    so a rerun at a *different* budget skips the expensive part.
    """
    import pysod.mace.selection as selection

    root, out = Path(root), Path(out)
    levels = sodpaths.levels_of(root, levels)
    strategy = strategy or selection.DEFAULT_STRATEGY
    if strategy not in selection.STRATEGIES:
        raise ValueError(
            f"strategy must be one of {', '.join(selection.STRATEGIES)}, "
            f"not {strategy!r}"
        )
    if (n is None) == (fraction is None):
        raise ValueError("give exactly one of n or fraction")
    if n is not None and n < 1:
        raise ValueError("n must be at least 1")
    if fraction is not None and not 0 < fraction <= 1:
        raise ValueError("fraction must be greater than 0 and at most 1")
    if coverage is not None and not 0 < coverage <= 1:
        raise ValueError("coverage must be greater than 0 and at most 1")

    # Resolve the structure file before the signature rather than after: the
    # signature has to record what will actually be read, so that naming the
    # same file explicitly is recognised as the same work rather than as a
    # different run. Reading FILER costs a line of INSOD.
    import pysod.structures as structures

    structure_name = structure or sodpaths.structure_filename(
        sodpaths.read_filer(root / "INSOD"))
    fmt = structures.structure_format(structure_name, structure_format)

    wanted_elements = parse_elements(elements)
    tokens = include_tokens(include, include_file)
    wanted_signature = signature_of(
        root, levels,
        structure=structure_name, format=fmt,
        elements=sorted(wanted_elements) if wanted_elements else None,
        strategy=strategy, seed=int(seed), n=n, fraction=fraction,
        coverage=coverage, include=sorted(tokens), curve=bool(curve),
    )

    finished = None if force else completed_selection(out)
    if finished is not None:
        sodpaths.check_reusable(out, finished.get("run_signature"), wanted_signature)
        if curve and not Path(curve).is_file():
            raise SodLayoutError(
                f"-out {out} already exists and holds this selection, but the "
                f"coverage curve\n       {curve} is missing. Use -force to redo it."
            )
        say(f"{out} already holds this selection "
            f"({len(finished.get('selected', []))} configurations); nothing to do.")
        say("  Use -force to redo it.")
        return _selection_from_manifest(out, finished, curve)
    if out.exists() and not force:
        # A selection file with no manifest beside it: not something this tool
        # can recognise as its own, so it is not overwritten on a guess.
        raise SodLayoutError(f"{out} already exists. Use -force to replace it.")

    import numpy as np

    import pysod.mace.descriptors as desc

    refs = structures.discover(root, levels, structure_name)
    if not refs:
        raise SodLayoutError(
            f"no cYY/ folders found in {', '.join(l.name for l in levels)}."
        )
    say(f"{len(refs)} configurations, reading {structure_name}"
        + (f", covering {', '.join(sorted(wanted_elements))} environments"
           if wanted_elements else ", covering every atom"))

    cache = Path(cache) if cache else None
    reused_descriptors = False
    if cache and cache.is_file():
        stored = np.load(cache, allow_pickle=False)
        if str(stored["structure"]) == structure_name and \
                str(stored["elements"]) == (
                    ",".join(sorted(wanted_elements)) if wanted_elements else ""):
            rows = stored["rows"]
            order = [str(v) for v in stored["configs"]]
            counts = stored["counts"]
            reused_descriptors = True
            say(f"  descriptors reused from {cache}")
    if not reused_descriptors:
        extractor = desc.load_extractor(
            desc.resolve_checkpoint(model, checkpoint),
            device=desc.resolve_device(device),
        )
        say(f"  model: {extractor.checkpoint.describe()} on {extractor.device}")
        collected, order, counts = [], [], []
        for position, ref in enumerate(refs, start=1):
            read = structures.read_structure(ref.structure, fmt, context=ref.rel)
            keep = [i for i, s in enumerate(read.symbols)
                    if wanted_elements is None or s in wanted_elements]
            if not keep:
                continue
            collected.append(extractor.descriptors(read.atoms, ref.rel)[keep])
            order.append(ref.rel)
            counts.append(len(keep))
            if position % 50 == 0 or position == len(refs):
                say(f"  descriptors: {position}/{len(refs)} configurations")
        if not order:
            raise SodLayoutError(
                "no configuration contains any of the requested elements."
            )
        rows = np.concatenate(collected)
        counts = np.array(counts)
        if cache:
            np.savez(cache, rows=rows, configs=np.array(order), counts=counts,
                     structure=structure_name,
                     elements=",".join(sorted(wanted_elements)) if wanted_elements else "")
            say(f"  descriptors cached in {cache}")

    edges = np.concatenate([[0], np.cumsum(counts)])
    atoms_of = {rel: np.arange(edges[i], edges[i + 1]) for i, rel in enumerate(order)}
    level_of = {rel: rel.split("/")[0] for rel in order}
    name_of = {(level_of[rel], int(rel.split("/c")[1], 10)): rel for rel in order}
    ensemble = selection.Ensemble(
        configs=list(order), level_of=level_of, atoms_of=atoms_of, rows=rows,
        degeneracy=read_degeneracies(levels, name_of),
    )

    include_set = expand_include(tokens, ensemble)
    if include_set:
        say(f"  including {len(include_set)} configuration(s) whatever the "
            "strategy picks")

    budget = n if n else max(1, round(fraction * len(order)))
    curve_points: list = []
    if coverage is not None:
        say(f"  stopping at {100.0 * coverage:.0f}% coverage, or {budget} "
            f"configurations, whichever comes first")
    chosen = selection.select(
        ensemble, budget, strategy, seed, include=include_set, target=coverage,
        curve=curve_points if strategy == "coverage" else None,
    )
    reached = curve_points[-1][1] if curve_points else None
    chosen = sorted(chosen, key=lambda c: (c.split("/")[0], int(c.split("/c")[1], 10)))
    per_level = {
        level: {
            "selected": sum(1 for c in chosen if level_of[c] == level),
            "candidates": sum(1 for c in order if level_of[c] == level),
        }
        for level in sorted({level_of[c] for c in order})
    }

    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        f"# configurations chosen by sod_mace_confselect.sh\n"
        f"# strategy: {strategy}   seed: {seed}\n"
        + (f"# coverage reached: {reached:.4f}"
           + (f" (target {coverage})" if coverage is not None else "")
           + "\n" if reached is not None else "")
        +
        f"# {len(chosen)} of {len(order)} candidates "
        f"({100.0 * len(chosen) / len(order):.1f}%)\n"
        + "\n".join(chosen) + "\n"
    )
    manifest_path = out.parent / MANIFEST_FILE
    manifest_path.write_text(json.dumps({
        "root": str(root),
        "levels": [level.name for level in levels],
        "run_signature": wanted_signature,
        "structure": {"filename": structure_name, "format": fmt},
        "elements": sorted(wanted_elements) if wanted_elements else None,
        "strategy": strategy,
        "included": sorted(include_set),
        "seed": seed,
        "budget": len(chosen),
        "budget_cap": budget,
        "coverage_target": coverage,
        "coverage_reached": reached,
        "candidates": len(order),
        "descriptor_atoms": int(rows.shape[0]),
        "descriptor_dim": int(rows.shape[1]),
        "per_level": per_level,
        "selected": chosen,
    }, indent=2) + "\n")
    say(f"  wrote {out} and {manifest_path}")
    if curve and curve_points:
        Path(curve).write_text(
            "# configurations   coverage\n"
            + "".join(f"{count}  {value:.6f}\n" for count, value in curve_points)
        )
        say(f"  wrote {curve}: {len(curve_points)} points")

    say("")
    say(f"Chose {len(chosen)} of {len(order)} configurations "
        f"({100.0 * len(chosen) / len(order):.1f}%) by {strategy}"
        + (f", reaching {100.0 * reached:.1f}% coverage." if reached is not None
           else "."))
    if coverage is not None and reached is not None and reached < coverage:
        say(f"  The {budget}-configuration cap was reached first: "
            f"{100.0 * reached:.1f}% coverage, short of the "
            f"{100.0 * coverage:.0f}% asked for. Raise -n to go further, or "
            f"accept this as what the budget buys.")
    for level, entry in per_level.items():
        if entry["selected"]:
            say(f"  {level}: {entry['selected']} of {entry['candidates']}")

    return Selection(
        root=root, levels=[level.name for level in levels],
        configurations=chosen, candidates=len(order), strategy=strategy,
        seed=seed, structure=structure_name, structure_format=fmt,
        elements=sorted(wanted_elements) if wanted_elements else None,
        included=sorted(include_set), budget_cap=budget,
        coverage_target=coverage, coverage_reached=reached,
        curve=list(curve_points), descriptor_atoms=int(rows.shape[0]),
        descriptor_dim=int(rows.shape[1]), per_level=per_level,
        out=out, manifest=manifest_path,
    )


__all__ = [
    "Selection", "select", "parse_elements", "include_tokens", "expand_include",
    "read_degeneracies", "completed_selection", "signature_of",
    "ALL_ELEMENTS", "SELECTION_FILE", "MANIFEST_FILE", "DEFAULT_MODEL",
]
