"""Fine-tuning a MACE foundation model on the DFT you calculated for a SOD study.

A SOD study enumerates an ensemble, picks a subset to calculate (see
``pysod.mace.confselect``) and runs DFT on it.  Those relaxations are already
paid for, and they are exactly the chemistry the rest of the ensemble is made
of.  Fine-tuning on them turns a general-purpose foundation model into one that
ranks *this* system's configurations properly, and ``sod_mace_run.sh
-checkpoint`` then re-ranks the whole ensemble with it.

    sod_comb.sh -> sod_gener.sh -> sod_mace_confselect.sh -> your calculator
                -> sod_mace_finetune.sh -> sod_mace_run.sh -checkpoint

The four workflows below are the tool, and they are importable: each takes
arguments and returns an object, so a notebook can run one without synthesising
a command line.

    from pysod.mace import finetune
    found = finetune.scan(root, levels)
    run   = finetune.train(root, levels, out="finetune", steps=16000)
    cv    = finetune.crossval(root, levels, out="cv", folds=5, steps=16000)
    cv.pooled["ranking_rmse_meV"]

The measured basis for the defaults is in ``docs/finetune.rst``; the short
version is that the budget is in optimizer steps rather than epochs, frames are
subsampled because consecutive ionic steps are near-duplicates, splits are by
configuration because frames within a trajectory leak, and models are scored at
the DFT geometries rather than at their own minima.

Only ``scan`` runs on the smaller stack (numpy, ASE, MACE).  Everything that
trains or scores needs ``nvalchemi-toolkit`` as well, exactly like
``sod_mace_run.sh``.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

from .data import (
    SODTree,
    Configuration,
    discover,
    load_frames,
    read_config_list,
    summarise,
    trajectory_span,
)
from .frames import DEFAULT_SAMPLE

DEFAULT_OUT = "finetune"
EXPORT_NAME = "mace_finetuned.model"
WEIGHTS_TAIL = "checkpoints/models/main/checkpoints/0.pt"
# Files that identify a directory as one of ours, for -force.
RUN_MARKERS = ("config.json", "crossval.json", "score.json",
               "run/config.json", "data/split.json", "fold0/run/config.json",
               "fold0/data/split.json")

# A relaxation started from an ideal enumerated geometry begins well above this.
SEEDED_FMAX = 0.5


@dataclass
class ScanResult:
    """What ``scan`` found: the tree, and how much of a relaxation path it covers."""

    tree: SODTree
    span: dict = field(default_factory=dict)
    seeded: bool = False
    n_trajectories: int = 0

    @property
    def configurations(self) -> list[Configuration]:
        return self.tree.configurations


@dataclass
class TrainingRun:
    """A model trained on every configuration, and the export made from it."""

    out: Path
    weights: Path
    config: dict
    exported: Path | None = None
    verification: dict | None = None
    n_configs: int = 0
    n_frames: int = 0


@dataclass
class CrossValidation:
    """Held-out accuracy: every configuration scored by a model that never saw it."""

    out: Path
    folds: list[dict]
    pooled: dict
    per_level: dict = field(default_factory=dict)


# ── scan ──────────────────────────────────────────────────────────────────────


def scan(root: Path, levels: list[Path], *, source: str | None = None,
         configs: set[str] | None = None, allow_incomplete: bool = False,
         span_sample: int = 12, say=print) -> ScanResult:
    """Report what DFT reference data is present, and whether it is usable.

    The relaxation-path check is the part worth reading.  Seeding a DFT
    relaxation from a geometry some potential has already relaxed saves ionic
    steps and costs two things: the training set then misses the early part of
    the path that a production relaxation actually traverses, and frame 0 of
    every trajectory sits at the seeding model's minimum, so the fitted
    correction is entangled with the model being corrected.
    """
    import numpy as np

    tree = discover(root, levels, source=source, configs=configs,
                    allow_incomplete=allow_incomplete)
    say(summarise(tree))

    result = ScanResult(tree=tree)
    if span_sample <= 0 or not tree.configurations:
        return result
    spans = [trajectory_span(load_frames(config, sample="all"))
             for config in tree.configurations[:span_sample]]
    spans = [span for span in spans if span]
    if not spans:
        return result

    initial = float(np.median([s["initial_fmax"] for s in spans]))
    final = float(np.median([s["final_fmax"] for s in spans]))
    displacement = float(np.median([s["displacement"] for s in spans]))
    result.span = {"initial_fmax": initial, "final_fmax": final,
                   "displacement": displacement}
    result.n_trajectories = len(spans)
    result.seeded = initial < SEEDED_FMAX

    say("")
    say(f"  relaxation-path coverage (median over {len(spans)} trajectories)")
    say(f"    initial fmax  {initial:.3f} eV/A")
    say(f"    final   fmax  {final:.3f} eV/A")
    say(f"    first-to-last displacement  {displacement:.3f} A")
    if result.seeded:
        say("")
        say(f"  NOTE: the initial forces are small ({initial:.3f} < {SEEDED_FMAX} eV/A), "
            "so these")
        say("  relaxations most likely started from an already-relaxed geometry "
            "rather than")
        say("  from the ideal parent configuration. The training set then covers "
            "only the end")
        say("  of the relaxation path, while a production relaxation starts at "
            "the parent")
        say("  geometry -- its early steps will be outside the training "
            "distribution.")
        say("  Prefer relaxing from the parent configuration when generating new "
            "reference")
        say("  data; for a set you already have, a handful of DFT single points "
            "along the")
        say("  parent-to-relaxed path is the cheap repair.")
    return result


# ── shared plumbing ───────────────────────────────────────────────────────────


def _parsed_tree(root, levels, source, configs, allow_incomplete, sample, say):
    from .data import parse_tree

    tree = discover(root, levels, source=source, configs=configs,
                    allow_incomplete=allow_incomplete)
    say(summarise(tree))
    if not tree.configurations:
        raise SystemExit(
            "Error: no configuration under the selected level(s) carries usable "
            "DFT output.\n"
            "       sod_mace_finetune.sh scan says what was found and why it was "
            "excluded.")
    return tree, parse_tree(tree, sample=sample, say=say)


def _weights_of(run_dir: Path) -> Path:
    return Path(run_dir) / WEIGHTS_TAIL


# ── train ─────────────────────────────────────────────────────────────────────


def train(root: Path, levels: list[Path], *, out: Path = DEFAULT_OUT,
          source: str | None = None, configs: set[str] | None = None,
          allow_incomplete: bool = False, sample: str = DEFAULT_SAMPLE,
          steps: int = 16000, batch_size: int = 8, mode: str = "last-block",
          lr: float | None = None, checkpoint: str = "medium-0b2",
          device: str = "cuda", reporter: str = "both", export: Path | None = None,
          verify: int = 3, force: bool = False, keepdata: bool = False,
          provenance: dict | None = None, say=print) -> TrainingRun:
    """Train on every available configuration and export a native MACE model.

    This model has seen all the data, so its accuracy cannot be measured on that
    data -- run :func:`crossval` at the same settings for an honest number.
    """
    import shutil

    from .export import export_native, verify_export
    from .train import finetune, load_mace
    from .data import write_split

    out = Path(out)
    tree, parsed = _parsed_tree(root, levels, source, configs, allow_incomplete,
                                sample, say)
    data_dir = out / "data"
    write_split(data_dir, parsed, dict.fromkeys(parsed["meta"], "train"), say=say)

    run_dir = out / "run"
    weights = finetune(data_dir, run_dir, steps=steps, batch_size=batch_size,
                       mode=mode, lr=lr, validate=False, checkpoint=checkpoint,
                       reporter=reporter, device=device, force=force,
                       provenance=provenance, say=say)

    model = load_mace(checkpoint, weights=str(weights), device=device)
    native = export_native(model, Path(export or out / EXPORT_NAME), say=say)
    verification = None
    if verify > 0:
        structures = []
        for config in tree.configurations[:verify]:
            frames = load_frames(config, sample="all")
            if frames:
                structures.append(frames[-1])
        if structures:
            verification = verify_export(model, native, structures, device=device,
                                         say=say)
    if not keepdata:
        shutil.rmtree(data_dir, ignore_errors=True)

    config = json.loads((run_dir / "config.json").read_text())
    return TrainingRun(
        out=out, weights=weights, config=config, exported=native,
        verification=verification, n_configs=len(parsed["meta"]),
        n_frames=sum(m["n_frames"] for m in parsed["meta"].values()),
    )


# ── crossval ──────────────────────────────────────────────────────────────────


def crossval(root: Path, levels: list[Path], *, out: Path = "crossval",
             source: str | None = None, configs: set[str] | None = None,
             allow_incomplete: bool = False, sample: str = DEFAULT_SAMPLE,
             folds: int = 5, seed: int = 0, steps: int = 16000,
             batch_size: int = 8, mode: str = "last-block", lr: float | None = None,
             checkpoint: str = "medium-0b2", device: str = "cuda",
             reporter: str = "both", force: bool = False, keepdata: bool = False,
             provenance: dict | None = None, say=print) -> CrossValidation:
    """k-fold: every configuration is scored by the model that never trained on it.

    Prefer this over a single held-out split for any number you intend to quote.
    On LTPO a 9-configuration test split said fine-tuning cut the ranking error
    by 23%; 5-fold over all 90 said 6.6% -- the single split overstated the
    benefit fourfold.
    """
    import shutil

    import numpy as np

    from .data import stratified_folds, write_split
    from .score import merge_folds, report, score
    from .train import finetune, load_mace

    out = Path(out)
    _, parsed = _parsed_tree(root, levels, source, configs, allow_incomplete,
                             sample, say)
    if len(parsed["meta"]) < folds:
        raise SystemExit(
            f"Error: {len(parsed['meta'])} configurations cannot be split into "
            f"{folds} folds. Use -folds {len(parsed['meta'])} or fewer.")
    fold_of = stratified_folds(parsed["meta"], folds, seed)

    results = []
    for fold in range(folds):
        say("")
        say(f"=== fold {fold} ===")
        data_dir = out / f"fold{fold}" / "data"
        split_of = {config: ("test" if assigned == fold else "train")
                    for config, assigned in fold_of.items()}
        write_split(data_dir, parsed, split_of, say=say)
        finetune(data_dir, out / f"fold{fold}" / "run", steps=steps,
                 batch_size=batch_size, mode=mode, lr=lr,
                 validate=False,             # the held-out fold *is* the test set
                 checkpoint=checkpoint, reporter=reporter, device=device,
                 force=force, provenance=provenance, say=say)
        model = load_mace(checkpoint,
                          weights=str(_weights_of(out / f"fold{fold}" / "run")),
                          device=device)
        model.eval()
        result = score(model, data_dir, "test", batch_size, device)
        report(result, f"fold{fold}", say=say)
        results.append(result)
        del model
        if not keepdata:
            shutil.rmtree(data_dir, ignore_errors=True)

    pooled = merge_folds(results)
    levels_seen = sorted({level for r in results for level in r["ranking"]})
    per_level = {
        level: {
            "spearman_mean": float(np.mean([r["ranking"][level]["spearman"]
                                            for r in results if level in r["ranking"]])),
            "rel_energy_rmse_meV_mean": float(np.mean(
                [r["ranking"][level]["rel_energy_rmse_meV"]
                 for r in results if level in r["ranking"]])),
        }
        for level in levels_seen
    }

    say("")
    say(f"=== cross-validation summary ({folds} folds, {steps} steps) ===")
    say(f"  held-out energy RMSE {pooled['energy_rmse_meV_cell']:.1f} meV/cell"
        f"   force RMSE {pooled['force_rmse_eV_A']:.4f} eV/A")
    if "stress_rmse_GPa" in pooled:
        say(f"  held-out stress RMSE {pooled['stress_rmse_GPa']:.4f} GPa")
    for level, entry in per_level.items():
        say(f"  [{level}] mean Spearman {entry['spearman_mean']:.4f}, "
            f"mean ranking RMSE {entry['rel_energy_rmse_meV_mean']:.1f} meV")
    if "ground_state_tests" in pooled:
        say(f"  ground state recovered in {pooled['ground_state_matches']}"
            f"/{pooled['ground_state_tests']} held-out level(s)")

    out.mkdir(parents=True, exist_ok=True)
    summary = {"folds": folds, "steps": steps, "sample": sample, "seed": seed,
               "provenance": provenance or {},
               "pooled": pooled, "ranking": per_level, "per_fold": results}
    (out / "crossval.json").write_text(json.dumps(summary, indent=1) + "\n")
    say(f"  wrote {out / 'crossval.json'}")
    return CrossValidation(out=out, folds=results, pooled=pooled, per_level=per_level)


# ── score ─────────────────────────────────────────────────────────────────────


def score_model(root: Path, levels: list[Path], *, out: Path = "score",
                weights: Path | None = None, source: str | None = None,
                configs: set[str] | None = None, allow_incomplete: bool = False,
                sample: str = DEFAULT_SAMPLE, batch_size: int = 8,
                checkpoint: str = "medium-0b2", device: str = "cuda",
                label: str | None = None, keepdata: bool = False,
                provenance: dict | None = None, say=print) -> dict:
    """Single-point metrics for one model over the configurations that have DFT.

    With no ``weights`` this scores the pretrained foundation model, which is
    the baseline every fine-tuning claim has to beat.  Note the model is scored
    on data it may have been trained on: use it to measure a *pretrained* model,
    or pass a fold's weights and its own held-out data.
    """
    import shutil

    from .data import write_split
    from .score import report, score
    from .train import load_mace

    out = Path(out)
    _, parsed = _parsed_tree(root, levels, source, configs, allow_incomplete,
                             sample, say)
    data_dir = out / "data"
    write_split(data_dir, parsed, dict.fromkeys(parsed["meta"], "test"), say=say)

    model = load_mace(checkpoint, weights=str(weights) if weights else None,
                      device=device)
    model.eval()
    result = score(model, data_dir, "test", batch_size, device)
    result["provenance"] = {**(provenance or {}),
                            "weights": str(weights) if weights else None}
    report(result, label or (str(weights) if weights else f"{checkpoint} (pretrained)"),
           say=say)
    (out / "score.json").write_text(json.dumps(result, indent=1) + "\n")
    say(f"  wrote {out / 'score.json'}")
    if not keepdata:
        shutil.rmtree(data_dir, ignore_errors=True)
    return result


__all__ = [
    "Configuration", "SODTree", "ScanResult", "TrainingRun", "CrossValidation",
    "scan", "train", "crossval", "score_model",
    "discover", "read_config_list", "summarise",
    "DEFAULT_OUT", "DEFAULT_SAMPLE", "EXPORT_NAME", "RUN_MARKERS",
]
