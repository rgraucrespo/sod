#!/usr/bin/env python3
"""Learn a per-atom property from sparse DFT labels, using frozen MACE descriptors.

Some SOD configuration directories hold an ``ATOMDATA`` file beside the
structure: a 1-based atom index and one property value per line, for however
many atoms someone has actually calculated.  This fits one small scalar readout
per target element on those labelled atoms, over the rotation-invariant
descriptors of a frozen pretrained MACE model, and then predicts the property
for every atom of the trained elements across the selected configurations --
including configurations with no ATOMDATA at all.

The two workflows below are the tool, and they are importable: each takes
arguments and returns an object, so a notebook can run one without synthesising
a command line.  ``pysod.cli.mace_trainlocal`` is the command-line skin over
them, and ``sod_mace_trainlocal.sh`` is how a user runs it.

    from pysod.mace import trainlocal
    run  = trainlocal.train(project, elements=["Sn"], out="runs/sn_shift")
    run.metrics["Sn"]["held_out"]["mae"]
    pred = trainlocal.predict(run.model_dir, project, out="runs/sn_pred")

**Both workflows are resumable.**  A chain with DFT in the middle is run,
abandoned for a week and resumed, so neither raises when the work is already
done: if ``out`` holds a finished run made with the same arguments, it is
returned with ``reused=True`` and nothing is recomputed.  A run made with
*different* arguments is a different result and is refused, naming what
differs; ``force=True`` replaces it either way.  The comparison is made against
the ``run_signature`` block that each run records in its own manifest -- see
:func:`signature_of`, which also says what is deliberately not part of it.

A root-level training run pools labels across levels into one readout per
element; it does not fit an independent readout per folder.

Needs numpy, ase, mace-torch and torch -- but not nvalchemi-toolkit; see
pysod/README.md.
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass, field
from pathlib import Path

import pysod.paths as sodpaths
from pysod.paths import SodLayoutError

RESOLVED_SETTINGS = "resolved_settings.yaml"
MANIFEST = "training_manifest.json"
SPLITS = "validation_splits.json"
METRICS = "metrics.json"
VALIDATION_CSV = "validation_predictions.csv"
PREDICTIONS_CSV = "predictions.csv"
MODEL_DIR = "model"

RUN_FILES = (RESOLVED_SETTINGS, MANIFEST, SPLITS, METRICS, VALIDATION_CSV, PREDICTIONS_CSV)
# Files that identify a directory as one of ours, for force=True.
RUN_MARKERS = (f"{MODEL_DIR}/bundle.json", *RUN_FILES)

DEFAULT_LABELS = "ATOMDATA"
DEFAULT_PREDICTIONS = "ATOMDATA_PRED"
DEFAULT_MODEL = "medium-0b2"

@dataclass
class TrainingRun:
    """One fitted readout per target element, and the reports written beside it."""

    out: Path
    model_dir: Path
    model_id: str
    elements: list[str]
    metrics: dict = field(default_factory=dict)
    notes: dict = field(default_factory=dict)
    n_labels: int = 0
    n_labelled_configurations: int = 0
    n_selected_configurations: int = 0
    skipped: list[str] = field(default_factory=list)
    excluded_labels: dict = field(default_factory=dict)
    inferred_elements: bool = False
    predictions: Predictions | None = None
    reused: bool = False


@dataclass
class Predictions:
    """Per-atom predictions written into each ``cYY/``, and their coverage."""

    out: Path
    model_id: str
    filename: str
    n_files: int = 0
    n_atoms: int = 0
    per_config: dict = field(default_factory=dict)
    skipped: list[str] = field(default_factory=list)
    reused: bool = False


# ── selecting the work ────────────────────────────────────────────────────────


def structure_choice(root: Path, structure: str | None, fmt: str | None) -> tuple[str, str]:
    """Structure filename and its format, an explicit choice winning over FILER."""
    import pysod.structures as data

    name = structure
    if not name:
        name = sodpaths.structure_filename(sodpaths.read_filer(Path(root) / "INSOD"))
    return name, data.structure_format(name, fmt)


def check_output_names(structure_name: str, labels_name: str, predictions_name: str) -> None:
    """A prediction must never be written over an input."""
    if predictions_name == labels_name:
        raise SodLayoutError(
            f"the prediction file and the label file are both {predictions_name!r}.\n"
            "       Predictions are never written into ATOMDATA. Use -predictions NAME."
        )
    if predictions_name == structure_name:
        raise SodLayoutError(
            f"the prediction file and the structure file are both "
            f"{predictions_name!r}. Use -predictions NAME."
        )


def check_collisions(refs, name: str, root: Path, force: bool, say) -> None:
    """Preflight every per-configuration output before any descriptor work."""
    clashes = [ref.directory / name for ref in refs if (ref.directory / name).is_file()]
    if not clashes:
        return
    if not force:
        shown = [str(path.relative_to(root)) for path in clashes[:8]]
        if len(clashes) > len(shown):
            shown.append(f"and {len(clashes) - len(shown)} more")
        plural = "s" if len(clashes) > 1 else ""
        raise SodLayoutError(
            f"{len(clashes)} existing {name} file{plural}: {', '.join(shown)}.\n"
            "       Refusing to overwrite. Use -force to replace."
        )
    say(f"  replacing {len(clashes)} existing {name} file(s) (-force)")


GROUPINGS = ("configuration", "composition")
READOUTS = ("ridge",)


def _check_arguments(readout: str, group_by: str, alpha: float,
                     alpha_grid, outer_folds: int, inner_folds: int) -> None:
    """Reject the enumerated and numeric arguments a caller can get wrong.

    The command line rejects these through argparse before they reach here, so
    this is for the Python caller: a notebook passing ``group_by="atom"`` should
    be told, not quietly given a grouping by configuration.
    """
    if readout not in READOUTS:
        raise ValueError(f"readout must be one of {', '.join(READOUTS)}, not {readout!r}")
    if group_by not in GROUPINGS:
        raise ValueError(
            f"group_by must be one of {', '.join(GROUPINGS)}, not {group_by!r}. "
            "Splits are never by atom."
        )
    if alpha < 0:
        raise ValueError("alpha must be non-negative")
    if outer_folds < 2 or inner_folds < 2:
        raise ValueError("outer_folds and inner_folds must both be at least 2")
    if alpha_grid is not None and (
        not list(alpha_grid)
        or any(isinstance(a, bool) or not isinstance(a, (int, float)) or a < 0
               for a in alpha_grid)
    ):
        raise ValueError("alpha_grid must be a list of non-negative numbers")


# ── resuming ──────────────────────────────────────────────────────────────────


# The signature rule itself is shared -- see pysod.paths.signature_of, which
# also says what is deliberately left out of one and why.  This tool adds
# nothing to it but its own argument list, and the completeness check below.
signature_of = sodpaths.signature_of


def completed_run(out) -> dict | None:
    """The manifest of a finished run in ``out``, or None if there is not one.

    "Finished" means the three files that only exist once a run has got to the
    end: the saved bundle, the manifest and the metrics.  A directory holding
    fewer than that is a partial run, and is never reused.
    """
    out = Path(out)
    required = (out / MODEL_DIR / "bundle.json", out / MANIFEST, out / METRICS)
    if not all(path.is_file() for path in required):
        return None
    try:
        return json.loads((out / MANIFEST).read_text())
    except (OSError, json.JSONDecodeError):
        return None


def _missing_prediction_files(root: Path, manifest: dict, name: str) -> list[str]:
    """Configurations the manifest says were written but whose file is now gone."""
    root = Path(root)
    missing = []
    for entry in manifest.get("configurations", []):
        rel = entry["configuration"]
        if not (root / rel / name).is_file():
            missing.append(rel)
    return missing


def _predictions_from_csv(out: Path, model_id: str, name: str) -> Predictions:
    """Rebuild the prediction table of a finished run from its own CSV.

    So that a reused run is the same object as a fresh one, rather than a
    thinner one a caller has to special-case.
    """
    import csv

    per_config: dict[str, list] = {}
    path = Path(out) / PREDICTIONS_CSV
    if path.is_file():
        with open(path, newline="") as handle:
            for row in csv.DictReader(handle):
                per_config.setdefault(row["configuration"], []).append(
                    (int(row["atom_index"]), float(row["prediction"]))
                )
    return Predictions(
        out=Path(out), model_id=model_id, filename=name,
        n_files=len(per_config),
        n_atoms=sum(len(rows) for rows in per_config.values()),
        per_config=per_config, reused=True,
    )


def _reuse_or_refuse(out: Path, root: Path, manifest: dict, wanted: dict,
                     predictions_name: str | None, say) -> dict:
    """Decide between reusing a finished run and refusing to disturb it.

    Returns the manifest when the run can be reused; raises otherwise.  Never
    returns a run whose per-configuration predictions have since been deleted:
    reporting a complete result while the files it names are missing is exactly
    the silent gap the positional-file rule in AGENTS.md exists to prevent.
    """
    sodpaths.check_reusable(out, manifest.get("run_signature"), wanted)
    if predictions_name:
        missing = _missing_prediction_files(root, manifest, predictions_name)
        if missing:
            shown = ", ".join(missing[:6])
            more = f" and {len(missing) - 6} more" if len(missing) > 6 else ""
            raise SodLayoutError(
                f"-out {out} already exists and holds this run, but "
                f"{len(missing)} of its\n"
                f"       {predictions_name} files are missing: {shown}{more}.\n"
                f"       The run is no longer complete. Use -force to redo it."
            )
    return manifest


# ── reading the inputs ────────────────────────────────────────────────────────


def read_inputs(root, refs, structure_name, fmt, labels_name, skip_missing, say, data):
    """Read and validate every selected structure, and any labels beside it.

    Structures come first and labels second, because a label can only be checked
    against the structure it indexes.  A labelled configuration with no readable
    structure is always fatal; an unlabelled one is fatal too unless
    ``skip_missing``, so that a run cannot report complete coverage after quietly
    stepping over a configuration it failed to read.
    """
    structures, labels, missing, unreadable = {}, {}, [], []
    for ref in refs:
        has_labels = ref.labels.is_file()
        if not ref.structure.is_file():
            (unreadable if has_labels else missing).append(ref)
            continue
        try:
            structure = data.read_structure(ref.structure, fmt, context=ref.rel)
        except data.TrainLocalError as exc:
            if has_labels:
                raise
            unreadable.append(ref)
            say(f"  ! {ref.rel}: {str(exc).splitlines()[0]}")
            continue
        structures[ref.rel] = structure
        if has_labels:
            label_set = data.read_atomdata(ref.labels, len(structure), context=ref.rel)
            labels[ref.rel] = label_set
            if not label_set.values:
                say(f"  ! {ref.rel}/{labels_name} contains no labels (empty or comments only)")

    absent = missing + unreadable
    if absent and not skip_missing:
        shown = ", ".join(ref.rel for ref in absent[:8])
        more = f" and {len(absent) - 8} more" if len(absent) > 8 else ""
        raise SodLayoutError(
            f"{len(absent)} selected configuration(s) have no readable "
            f"{structure_name}: {shown}{more}.\n"
            "       Coverage would be incomplete, so this is an error. "
            "Use -skipmissing to continue anyway."
        )
    if absent:
        say(f"  warning: skipping {len(absent)} configuration(s) with no readable "
            f"{structure_name} (-skipmissing)")
    return structures, labels, absent


def resolve_elements(structures, labels, requested):
    """Decide which elements get a readout, and count what an explicit filter drops."""
    present: dict[str, int] = {}
    for rel, label_set in labels.items():
        symbols = structures[rel].symbols
        for index in label_set.values:
            symbol = symbols[index - 1]
            present[symbol] = present.get(symbol, 0) + 1
    if not present:
        raise SodLayoutError(
            "no labels found in any selected configuration.\n"
            "       Nothing can be trained. Check the -labels filename and the "
            "levels selected."
        )
    if requested is None:
        return sorted(present), {}, True
    targets = sorted(set(requested))
    unknown = [element for element in targets if element not in present]
    if len(unknown) == len(targets):
        raise SodLayoutError(
            f"none of the requested elements ({', '.join(targets)}) carry labels.\n"
            f"       Labelled elements found: "
            f"{', '.join(f'{k} ({v})' for k, v in sorted(present.items()))}"
        )
    excluded = {k: v for k, v in sorted(present.items()) if k not in targets}
    return targets, excluded, False


# ── descriptors ───────────────────────────────────────────────────────────────


def iter_target_rows(extractor, structures, refs, targets, say):
    """Stream ``(ref, structure, rows, positions)`` for the target-element atoms.

    The whole periodic structure goes into MACE -- every La, Zr and O still
    shapes the environment of a labelled Sn -- and only afterwards are the rows
    of the trained elements taken.  Only those rows leave this function, so
    memory grows with the number of target atoms rather than with all atoms of a
    large ensemble, and each configuration is described exactly once per run.
    """
    import numpy as np

    total = len(refs)
    for position, ref in enumerate(refs, start=1):
        structure = structures.get(ref.rel)
        if structure is not None:
            wanted = [
                index for index, symbol in enumerate(structure.symbols)
                if symbol in targets
            ]
            if wanted:
                rows = extractor.descriptors(structure.atoms, ref.rel)[wanted]
            else:
                rows = np.zeros((0, 0), dtype=np.float64)
            yield ref, structure, rows, wanted
        if position % 50 == 0 or position == total:
            say(f"  descriptors: {position}/{total} configurations")


def collect_target_rows(extractor, structures, refs, targets, say):
    """Retain the target-element rows of every configuration, keyed by nXX/cYY."""
    return {
        ref.rel: (rows, wanted)
        for ref, _structure, rows, wanted
        in iter_target_rows(extractor, structures, refs, targets, say)
    }


def training_matrix(structures, labels, kept, targets, group_by):
    """Assemble the labelled rows, per element, with their provenance."""
    import numpy as np

    from pysod.structures import Sample

    per_element: dict[str, dict[str, list]] = {
        element: {"X": [], "y": [], "rel": [], "group": [], "atom": []}
        for element in targets
    }
    samples: list[Sample] = []
    excluded_labels = 0
    for rel, label_set in sorted(labels.items()):
        structure = structures.get(rel)
        if structure is None or rel not in kept:
            continue
        rows, wanted = kept[rel]
        position_of = {atom: row for row, atom in enumerate(wanted)}
        level, config = rel.split("/", 1)
        group = level if group_by == "composition" else rel
        for atom_index, value in label_set.values.items():
            symbol = structure.symbols[atom_index - 1]
            if symbol not in per_element:
                excluded_labels += 1
                continue
            bucket = per_element[symbol]
            bucket["X"].append(rows[position_of[atom_index - 1]])
            bucket["y"].append(value)
            bucket["rel"].append(rel)
            bucket["group"].append(group)
            bucket["atom"].append(atom_index)
            samples.append(
                Sample(
                    rel=rel, level=level, group=group, atom_index=atom_index,
                    number=structure.numbers[atom_index - 1], symbol=symbol,
                    value=value, structure_file=structure.path.name,
                    structure_digest=structure.digest, label_file=str(label_set.path),
                )
            )
    for element, bucket in per_element.items():
        bucket["X"] = np.asarray(bucket["X"], dtype=np.float64)
    return per_element, samples, excluded_labels


# ── writing results ───────────────────────────────────────────────────────────


def write_atom_predictions(path: Path, header: dict, rows) -> None:
    """Two columns, sorted by 1-based atom index, with provenance comments.

    A configuration containing no atom of any trained element still gets a file:
    an explicit empty result, so that a missing prediction and a genuinely empty
    one cannot be confused.
    """
    lines = [
        f"# property: {header['property']}",
        f"# units: {header['units']}",
        f"# model_id: {header['model_id']}",
        f"# structure: {header['structure']} ({header['format']})",
        f"# elements: {', '.join(header['elements'])}",
    ]
    if not rows:
        lines.append("# no atom of any trained element occurs in this configuration")
    lines.append("# atom_index predicted_value")
    for atom_index, value in sorted(rows):
        lines.append(f"{atom_index}  {value:.6f}")
    path.write_text("\n".join(lines) + "\n")


def write_csv(path: Path, columns, rows) -> None:
    import csv

    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(columns)
        writer.writerows(rows)


def emit_atom_predictions(refs, structures, header, per_config, name, say) -> tuple[int, int]:
    """Write one prediction file per selected configuration and report coverage."""
    written = 0
    for ref in refs:
        if ref.rel not in structures:
            continue
        write_atom_predictions(ref.directory / name, header, per_config.get(ref.rel, []))
        written += 1
    covered = sum(len(rows) for rows in per_config.values())
    say(f"  wrote {written} {name} files, {covered} predicted atoms")
    return written, covered


def software_versions() -> dict:
    import platform
    import subprocess

    import pysod.mace.readout as model

    # The readout fit runs under a BLAS thread cap, and the thread count changes
    # summation order, so it moves results in the last bits. Recorded, like the
    # device, rather than pretended away.
    versions = {
        "python": platform.python_version(),
        "blas_thread_cap": max(1, min(model.BLAS_THREAD_CAP, os.cpu_count() or 1)),
    }
    for name in ("numpy", "torch", "ase", "mace"):
        try:
            module = __import__(name)
            versions[name] = getattr(module, "__version__", "unknown")
        except Exception:
            versions[name] = None
    try:
        revision = subprocess.run(
            ["git", "-C", str(Path(__file__).resolve().parent), "rev-parse", "--short", "HEAD"],
            capture_output=True, text=True, timeout=5,
        )
        versions["sod_revision"] = revision.stdout.strip() or None
    except Exception:
        versions["sod_revision"] = None
    return versions


# ── train ─────────────────────────────────────────────────────────────────────


def train(root, levels=None, *, out, structure: str | None = None,
          structure_format: str | None = None, labels: str = DEFAULT_LABELS,
          elements=None, property_name: str = "property", units: str = "",
          reference: str = "", model: str = DEFAULT_MODEL,
          checkpoint: str | None = None, device: str = "auto",
          readout: str = "ridge", alpha: float = 1.0, alpha_grid=None,
          group_by: str = "configuration", outer_folds: int = 5,
          inner_folds: int = 3, seed: int = 42, write_predictions: bool = True,
          predictions_name: str = DEFAULT_PREDICTIONS,
          embed_checkpoint: bool = False, skip_missing: bool = False,
          force: bool = False, settings_text: str | None = None,
          say=print) -> TrainingRun:
    """Fit one readout per target element, assess it, and predict every eligible site.

    Returns a :class:`TrainingRun`.  If ``out`` already holds a finished run
    made with the same arguments, that run is returned untouched with
    ``reused=True``; see the module docstring for the rest of the rule.

    ``settings_text``, when given, is written to ``resolved_settings.yaml`` in
    the run directory.  It is how the command-line skin records the merge of
    defaults, settings file and command line, which is a fact about the *call*
    and not something this function can reconstruct.
    """
    # Deliberately no heavy imports yet: deciding that a run is already done
    # reads JSON and stats files, and must not need torch or a GPU.  numpy, the
    # descriptors and the readout are imported below, once there is work to do.
    import pysod.structures as data

    root, out = Path(root), Path(out)
    _check_arguments(readout, group_by, alpha, alpha_grid, outer_folds, inner_folds)
    levels = sodpaths.levels_of(root, levels)
    structure_name, fmt = structure_choice(root, structure, structure_format)
    check_output_names(structure_name, labels, predictions_name)
    if elements is not None:
        elements = [str(element) for element in elements]

    wanted_signature = signature_of(
        root, levels,
        structure=structure_name, format=fmt, labels=labels,
        elements=sorted(elements) if elements else None,
        property=property_name, units=units, reference=reference,
        model=model, checkpoint=str(checkpoint) if checkpoint else None,
        readout=readout, alpha=float(alpha),
        alpha_grid=[float(a) for a in alpha_grid] if alpha_grid else None,
        group_by=group_by, outer_folds=int(outer_folds),
        inner_folds=int(inner_folds), seed=int(seed),
        write_predictions=bool(write_predictions),
        predictions=predictions_name if write_predictions else None,
        embed_checkpoint=bool(embed_checkpoint), skip_missing=bool(skip_missing),
    )

    finished = None if force else completed_run(out)
    if finished is not None:
        _reuse_or_refuse(
            out, root, finished, wanted_signature,
            predictions_name if write_predictions else None, say,
        )
        say(f"{out} already holds this run ({finished['model_id']}); nothing to do.")
        say("  Use -force to redo it.")
        return _reuse(out, root, finished, write_predictions)

    # Refuse a partial run even in a bare interpreter. Keep destructive
    # replacement until after imports and configuration discovery succeed.
    if not force:
        sodpaths.prepare_run_dir(out, False, RUN_MARKERS)

    import numpy as np

    import pysod.mace.descriptors as desc
    import pysod.mace.readout as model_io

    refs = data.discover(root, levels, structure_name, labels)
    if not refs:
        raise SodLayoutError(
            f"no cYY/ folders found in {', '.join(level.name for level in levels)}."
        )
    say(f"{len(refs)} configurations selected from "
        f"{len(levels)} level(s), reading {structure_name}")

    if force:
        sodpaths.prepare_run_dir(out, True, RUN_MARKERS)
    if write_predictions:
        check_collisions(refs, predictions_name, root, force, say)

    structures, label_sets, absent = read_inputs(
        root, refs, structure_name, fmt, labels, skip_missing, say, data
    )

    n_labels = sum(len(label_set) for label_set in label_sets.values())
    say(f"  {len(label_sets)} labelled configurations, {n_labels} labelled atoms")
    targets, excluded, inferred = resolve_elements(structures, label_sets, elements)
    say(f"  target elements: {', '.join(targets)}"
        f"{' (inferred from the labels)' if inferred else ''}")
    if excluded:
        say("  excluded by the element filter: "
            + ", ".join(f"{k} ({v} labels)" for k, v in excluded.items()))

    # Resolve and describe everything expensive before paying for it.
    reference_model = desc.resolve_checkpoint(model, checkpoint)
    resolved_device = desc.resolve_device(device)
    say(f"  model: {reference_model.describe()} on {resolved_device}, float64")
    say(f"  property: {property_name} [{units}]  grouping: by {group_by}")
    if not write_predictions:
        say(f"  -nopredict: no {predictions_name} files will be written")

    extractor = desc.load_extractor(reference_model, device=resolved_device)
    wanted_refs = refs if write_predictions else [
        ref for ref in refs if ref.rel in label_sets
    ]
    kept = collect_target_rows(extractor, structures, wanted_refs, set(targets), say)
    say(f"  descriptor dimension: {extractor.dim}")

    per_element, _samples, dropped = training_matrix(
        structures, label_sets, kept, targets, group_by
    )

    grid = tuple(alpha_grid) if alpha_grid else model_io.ALPHA_GRID
    results, models = {}, {}
    for element in targets:
        bucket = per_element[element]
        if len(bucket["y"]) == 0:
            say(f"  {element}: no labels after filtering, skipped")
            continue
        result = model_io.assess_element(
            element, bucket["X"], np.asarray(bucket["y"], dtype=np.float64),
            bucket["rel"], bucket["group"], bucket["atom"],
            units=units, alpha_grid=grid, fixed_alpha=alpha,
            outer_folds=outer_folds, inner_folds=inner_folds, seed=seed,
        )
        results[element] = result
        models[element] = result.model
        held = result.metrics["held_out"]
        base = result.metrics["baseline_training_mean"]
        say(f"  {element}: {result.metrics['n_labels']} labels in "
            f"{result.metrics['n_groups']} groups, {result.metrics['protocol']}")
        if held["mae"] is None:
            say(f"       no held-out metrics ({result.metrics['assessment_kind']})")
        else:
            say(f"       held-out MAE {held['mae']:.4f} {units}, "
                f"RMSE {held['rmse']:.4f}  "
                f"(training-mean baseline MAE {base['mae']:.4f})")
        for note in result.notes:
            say(f"       note: {note}")

    if not models:
        raise SodLayoutError("no element had usable labels; nothing was fitted.")

    meta = {
        "property": {
            "name": property_name, "units": units, "reference": reference,
        },
        "checkpoint": {
            "source": reference_model.source, "path": str(reference_model.path),
            "sha256": reference_model.digest, "size": reference_model.size,
            "embedded": False,
        },
        "descriptors": {
            "invariants_only": True, "num_layers": "all", "dim": extractor.dim,
            "dtype": "float64", "device": resolved_device,
            "message_passing_layers": extractor.num_interactions,
            "deterministic": extractor.deterministic,
        },
        "elements": {"supported": sorted(extractor.elements)},
        "structure": {
            "filename": structure_name, "format": fmt, "atom_index_base": 1,
            "geometry_policy": f"labels are attached to the geometry in "
            f"{structure_name}; no relaxation is performed by this tool",
        },
        "readout": {"type": readout},
        "validation": {
            "group_by": group_by, "outer_folds": outer_folds,
            "inner_folds": inner_folds, "seed": seed,
        },
        "software": software_versions(),
        "data": {
            "n_labels": n_labels,
            "n_labelled_configurations": len(label_sets),
            "n_selected_configurations": len(structures),
            "labels_excluded_by_element_filter": dropped,
        },
    }
    meta = model_io.save_bundle(
        out / MODEL_DIR, meta, models,
        checkpoint=reference_model.path if embed_checkpoint else None,
    )
    model_id = meta["model_id"]
    say(f"  saved {out / MODEL_DIR} ({model_id})")

    if settings_text is not None:
        (out / RESOLVED_SETTINGS).write_text(settings_text)
    (out / SPLITS).write_text(json.dumps(
        {element: result.splits for element, result in results.items()}, indent=2
    ) + "\n")
    (out / METRICS).write_text(json.dumps({
        "model_id": model_id,
        "property": meta["property"],
        "grouping": group_by,
        "elements": {element: result.metrics for element, result in results.items()},
        "notes": {element: list(result.notes) for element, result in results.items()},
    }, indent=2) + "\n")

    write_csv(
        out / VALIDATION_CSV,
        ["configuration", "group", "atom_index", "element", "truth", "prediction",
         "residual", "fold", "assessment"],
        [
            [p.rel, p.group, p.atom_index, p.symbol, f"{p.truth:.8g}",
             f"{p.prediction:.8g}", f"{p.prediction - p.truth:.8g}", p.fold, p.role]
            for result in results.values() for p in result.validation
        ],
    )
    say(f"  wrote {out}/{METRICS}, {VALIDATION_CSV} and the run manifest")

    predictions = None
    if write_predictions:
        header = {
            "property": property_name, "units": units, "model_id": model_id,
            "structure": structure_name, "format": fmt, "elements": sorted(models),
        }
        label_of = {
            (rel, index): value
            for rel, label_set in label_sets.items()
            for index, value in label_set.values.items()
        }
        per_config: dict[str, list] = {}
        table = []
        for ref in refs:
            structure = structures.get(ref.rel)
            if structure is None:
                continue
            rows, wanted = kept[ref.rel]
            rows_out = []
            for element, element_model in models.items():
                take = [
                    position for position, atom in enumerate(wanted)
                    if structure.symbols[atom] == element
                ]
                if not take:
                    continue
                values = element_model.predict(rows[take])
                for position, value in zip(take, values):
                    atom_index = wanted[position] + 1
                    rows_out.append((atom_index, float(value)))
                    truth = label_of.get((ref.rel, atom_index))
                    table.append([
                        ref.rel, ref.level, atom_index, element, f"{value:.8g}",
                        "yes" if truth is not None else "no",
                        "" if truth is None else f"{truth:.8g}",
                        "" if truth is None else f"{value - truth:.8g}",
                    ])
            per_config[ref.rel] = rows_out

        write_csv(
            out / PREDICTIONS_CSV,
            ["configuration", "level", "atom_index", "element", "prediction",
             "has_dft_label", "dft_label", "fitted_residual"],
            table,
        )
        written, covered = emit_atom_predictions(
            refs, structures, header, per_config, predictions_name, say
        )
        predictions = Predictions(
            out=out, model_id=model_id, filename=predictions_name,
            n_files=written, n_atoms=covered, per_config=per_config,
            skipped=[ref.rel for ref in absent],
        )

    (out / MANIFEST).write_text(json.dumps({
        "root": str(root),
        "levels": [level.name for level in levels],
        "run_signature": wanted_signature,
        "model_id": model_id,
        "structure": {"filename": structure_name, "format": fmt},
        "labels": {"filename": labels},
        "elements": {
            "target": targets, "inferred": inferred,
            "excluded_labels_by_element": excluded,
        },
        "predictions": None if predictions is None else {
            "filename": predictions.filename, "n_files": predictions.n_files,
            "n_atoms": predictions.n_atoms,
        },
        "skipped_configurations": [ref.rel for ref in absent],
        "configurations": [
            {
                "configuration": rel,
                "structure_file": structures[rel].path.name,
                "structure_sha256": structures[rel].digest,
                "n_atoms": len(structures[rel]),
                "label_file": str(label_sets[rel].path.name) if rel in label_sets else None,
                "label_sha256": label_sets[rel].digest if rel in label_sets else None,
                "n_labels": len(label_sets[rel]) if rel in label_sets else 0,
            }
            for rel in sorted(structures)
        ],
    }, indent=2) + "\n")

    return TrainingRun(
        out=out, model_dir=out / MODEL_DIR, model_id=model_id,
        elements=sorted(models),
        metrics={element: result.metrics for element, result in results.items()},
        notes={element: list(result.notes) for element, result in results.items()},
        n_labels=n_labels, n_labelled_configurations=len(label_sets),
        n_selected_configurations=len(structures),
        skipped=[ref.rel for ref in absent], excluded_labels=excluded,
        inferred_elements=inferred, predictions=predictions,
    )


def _reuse(out: Path, root: Path, manifest: dict, write_predictions: bool) -> TrainingRun:
    """Rebuild the :class:`TrainingRun` of a finished run from what it wrote."""
    metrics = json.loads((Path(out) / METRICS).read_text())
    recorded = manifest.get("predictions") or {}
    predictions = None
    if write_predictions and recorded:
        predictions = _predictions_from_csv(
            out, metrics["model_id"], recorded["filename"]
        )
    data_block = json.loads(
        (Path(out) / MODEL_DIR / "bundle.json").read_text()
    ).get("data", {})
    return TrainingRun(
        out=Path(out), model_dir=Path(out) / MODEL_DIR,
        model_id=metrics["model_id"],
        elements=sorted(metrics.get("elements", {})),
        metrics=metrics.get("elements", {}),
        notes=metrics.get("notes", {}),
        n_labels=data_block.get("n_labels", 0),
        n_labelled_configurations=data_block.get("n_labelled_configurations", 0),
        n_selected_configurations=data_block.get("n_selected_configurations", 0),
        skipped=list(manifest.get("skipped_configurations", [])),
        excluded_labels=manifest.get("elements", {}).get(
            "excluded_labels_by_element", {}
        ),
        inferred_elements=bool(manifest.get("elements", {}).get("inferred", False)),
        predictions=predictions, reused=True,
    )


# ── predict ───────────────────────────────────────────────────────────────────


def predict(trained, root, levels=None, *, out, structure: str | None = None,
            structure_format: str | None = None,
            predictions_name: str = DEFAULT_PREDICTIONS, device: str = "auto",
            skip_missing: bool = False, force: bool = False,
            say=print) -> Predictions:
    """Predict from a saved bundle.  No labels are read; the model is not touched.

    Returns a :class:`Predictions`.  Resumable on the same terms as
    :func:`train`: a finished prediction run in ``out`` made from the same
    bundle over the same configurations is returned with ``reused=True``.
    """
    import pysod.structures as data
    import pysod.mace.descriptors as desc
    import pysod.mace.readout as model_io

    root, out, trained = Path(root), Path(out), Path(trained)
    levels = sodpaths.levels_of(root, levels)
    bundle = model_io.load_bundle(trained)
    checkpoint_path, digest = model_io.bundle_checkpoint(bundle)

    targets = set(bundle.elements)
    prop = bundle.meta["property"]
    say(f"Model: {bundle.meta['model_id']} — {prop['name']} [{prop['units']}], "
        f"elements {', '.join(sorted(targets))}")
    say(f"  checkpoint verified: {checkpoint_path} (sha256 {digest[:12]}…)")

    # The bundle records the structure it was fitted on; an explicit structure
    # may point at a different one, which is a real choice and is therefore
    # reported, not silently accepted or silently overridden.
    fitted_on = bundle.meta["structure"]
    structure_name = structure or fitted_on["filename"]
    fmt = structure_format or (
        fitted_on["format"] if structure_name == fitted_on["filename"] else None
    )
    fmt = data.structure_format(structure_name, fmt)
    if structure_name != fitted_on["filename"]:
        say(f"  warning: predicting on {structure_name}, but the model was fitted "
            f"on {fitted_on['filename']}")

    check_output_names(structure_name, DEFAULT_LABELS, predictions_name)
    wanted_signature = signature_of(
        root, levels,
        model_id=bundle.meta["model_id"], checkpoint_sha256=digest,
        structure=structure_name, format=fmt, predictions=predictions_name,
        skip_missing=bool(skip_missing),
    )

    finished = None if force else _completed_prediction(out)
    if finished is not None:
        _reuse_or_refuse(out, root, finished, wanted_signature,
                         predictions_name, say)
        say(f"{out} already holds this prediction run; nothing to do.")
        say("  Use -force to redo it.")
        return _predictions_from_csv(out, bundle.meta["model_id"], predictions_name)

    refs = data.discover(root, levels, structure_name, DEFAULT_LABELS)
    if not refs:
        raise SodLayoutError(
            f"no cYY/ folders found in {', '.join(level.name for level in levels)}."
        )
    sodpaths.prepare_run_dir(out, force, (MANIFEST, PREDICTIONS_CSV))
    check_collisions(refs, predictions_name, root, force, say)
    say(f"{len(refs)} configurations selected, reading {structure_name}")

    structures, unreadable = {}, []
    for ref in refs:
        try:
            structures[ref.rel] = data.read_structure(ref.structure, fmt, context=ref.rel)
        except data.TrainLocalError as exc:
            unreadable.append(ref)
            say(f"  ! {ref.rel}: {str(exc).splitlines()[0]}")
    if unreadable and not skip_missing:
        raise SodLayoutError(
            f"{len(unreadable)} selected configuration(s) have no readable "
            f"{structure_name}.\n"
            "       Coverage would be incomplete, so this is an error. "
            "Use -skipmissing to continue anyway."
        )

    extractor = desc.load_extractor(
        desc.resolve_checkpoint(checkpoint=checkpoint_path),
        device=desc.resolve_device(device),
    )

    header = {
        "property": prop["name"], "units": prop["units"],
        "model_id": bundle.meta["model_id"], "structure": structure_name,
        "format": fmt, "elements": sorted(targets),
    }
    out.mkdir(parents=True, exist_ok=True)
    per_config, table, checked = {}, [], False
    for ref, structure_read, rows, wanted in iter_target_rows(
        extractor, structures, refs, targets, say
    ):
        if not checked and rows.size:
            if rows.shape[1] != bundle.dim:
                raise SodLayoutError(
                    f"descriptor width {rows.shape[1]} does not match the "
                    f"bundle's D={bundle.dim}.\n"
                    "       The saved readout cannot be applied to these features."
                )
            checked = True
        rows_out = []
        for element, element_model in bundle.models.items():
            take = [
                position for position, atom in enumerate(wanted)
                if structure_read.symbols[atom] == element
            ]
            if not take:
                continue
            for position, value in zip(take, element_model.predict(rows[take])):
                atom_index = wanted[position] + 1
                rows_out.append((atom_index, float(value)))
                table.append([ref.rel, ref.level, atom_index, element, f"{value:.8g}"])
        per_config[ref.rel] = rows_out

    write_csv(
        out / PREDICTIONS_CSV,
        ["configuration", "level", "atom_index", "element", "prediction"],
        table,
    )
    written, covered = emit_atom_predictions(
        refs, structures, header, per_config, predictions_name, say
    )
    (out / MANIFEST).write_text(json.dumps({
        "model": str(trained.resolve()),
        "model_id": bundle.meta["model_id"],
        "checkpoint_sha256": digest,
        "root": str(root),
        "levels": [level.name for level in levels],
        "run_signature": wanted_signature,
        "structure": {"filename": structure_name, "format": fmt},
        "fitted_on_structure": fitted_on,
        "predictions": {
            "filename": predictions_name, "n_files": written, "n_atoms": covered,
        },
        "skipped_configurations": [ref.rel for ref in unreadable],
        "configurations": [
            {
                "configuration": rel,
                "structure_sha256": structures[rel].digest,
                "n_atoms": len(structures[rel]),
                "n_predicted": len(per_config.get(rel, [])),
            }
            for rel in sorted(structures)
        ],
    }, indent=2) + "\n")

    return Predictions(
        out=out, model_id=bundle.meta["model_id"], filename=predictions_name,
        n_files=written, n_atoms=covered, per_config=per_config,
        skipped=[ref.rel for ref in unreadable],
    )


def _completed_prediction(out) -> dict | None:
    """The manifest of a finished prediction run in ``out``, or None."""
    out = Path(out)
    if not ((out / MANIFEST).is_file() and (out / PREDICTIONS_CSV).is_file()):
        return None
    try:
        return json.loads((out / MANIFEST).read_text())
    except (OSError, json.JSONDecodeError):
        return None


__all__ = [
    "TrainingRun", "Predictions", "train", "predict",
    "GROUPINGS", "READOUTS",
    "structure_choice", "signature_of", "completed_run",
    "read_inputs", "resolve_elements", "training_matrix",
    "iter_target_rows", "collect_target_rows",
    "write_atom_predictions", "emit_atom_predictions", "software_versions",
    "MODEL_DIR", "MANIFEST", "METRICS", "SPLITS", "PREDICTIONS_CSV",
    "VALIDATION_CSV", "RESOLVED_SETTINGS", "RUN_FILES", "RUN_MARKERS",
    "DEFAULT_LABELS", "DEFAULT_PREDICTIONS", "DEFAULT_MODEL",
]
