"""Fine-tuning a MACE foundation model on SOD DFT data.

The settings here were established by measurement rather than inherited, and
the comments say which:

* ``devices=[...]`` must be explicit.  The strategy moves each batch to
  ``devices[0]``, which defaults to CPU and otherwise splits a CUDA batch
  across devices, failing inside the neighbour-list build.
* ``NeighborListHook`` at ``BEFORE_FORWARD``: cells vary frame to frame, so the
  list is rebuilt every batch, and the stage is shared with validation.
* Loss weights are **solved for**, not guessed -- see :func:`auto_balance`.
* The budget is in optimizer **steps**, not epochs.  Frame sampling changes the
  steps per epoch by a factor of three, so an epoch count is not portable.
* Only the last interaction block and the readouts are trained by default.  A
  SOD study supplies tens to a few hundred independent configurations against
  ~9M parameters; freezing most of the network is a regulariser matched to that.

**Why layer freezing rather than multi-head replay.**  MACE's own recommended
route attaches a second readout head and replays ~10k structures from the
pretraining distribution to prevent catastrophic forgetting.  This tool freezes
instead, deliberately: the SOD workflow enumerates orderings, relaxes them and
ranks them, so inference sits *inside* the fine-tuning domain and replay
gradients would trade in-domain accuracy for a property the workflow never
exercises.  Forgetting was measured on LTPO rather than assumed -- 5-8 meV/atom
and 1-6% relative force drift on untrained elements and binaries, but 30-50% on
molecules.  If the model will be reused on molecular or low-coordination
systems, use ``mace_run_train --multiheads_finetuning`` directly instead;
nvalchemi's ``MACEWrapper`` does not implement ``add_output_head``, so
multi-head is not reachable from here.
"""

from __future__ import annotations

import fnmatch
import json
import shutil
from pathlib import Path

import torch

from nvalchemi.data.datapipes import AtomicDataZarrReader, DataLoader, InMemoryDataset
from nvalchemi.hooks import (
    NeighborListHook,
    ReportingOrchestrator,
    RichReporter,
    TensorBoardReporter,
)
from nvalchemi.models.base import NeighborConfig
from nvalchemi.models.mace import MACEWrapper
from nvalchemi.training import (
    CheckpointHook,
    ComposedLossFunction,
    EMAHook,
    EnergyMSELoss,
    FineTuningStrategy,
    ForceMSELoss,
    OptimizerConfig,
    StressMSELoss,
    TrainingStage,
    ValidationConfig,
    assemble_loss_targets,
    default_training_fn,
)

MODES = ("readout", "last-block", "full")
DEFAULT_MODE = "last-block"
DEFAULT_STEPS = 16000

TERMS = ("energy", "forces", "stress")
# Forces are weighted at least as heavily as energy: on relaxation-trajectory
# data a pretrained MLIP is often *worse* at forces than predicting zero, and
# force accuracy is what makes relaxed geometries -- hence energies -- correct.
DEFAULT_RATIO = {"energy": 10.0, "forces": 10.0, "stress": 5.0}


# ── model ─────────────────────────────────────────────────────────────────────


def load_mace(checkpoint: str = "medium-0b2", weights: str | Path | None = None,
              device: str = "cuda") -> MACEWrapper:
    """Foundation model, optionally with fine-tuned weights applied over it.

    ``checkpoint`` is a foundation-model name, or the path of a local
    torch-serialised MACE model -- including one this tool exported earlier, so
    a second round of fine-tuning can start where the first stopped.
    ``MACEWrapper.from_checkpoint`` does not accept those files, which is why a
    path is loaded and wrapped directly, exactly as ``pysod.mace.backend`` does.
    """
    local = Path(str(checkpoint)).expanduser()
    if local.is_file():
        raw = torch.load(local, map_location=device, weights_only=False)
        model = MACEWrapper(raw.to(device).float())
    else:
        model = MACEWrapper.from_checkpoint(
            checkpoint, device=torch.device(device), dtype=torch.float32,
            enable_cueq=False,
            compile_model=False,    # compiling freezes parameters: inference only
        )
    if weights:
        state = torch.load(weights, map_location=device, weights_only=False)
        if isinstance(state, dict):
            state = state.get("state_dict", state)
        missing, unexpected = model.load_state_dict(state, strict=False)
        if missing or unexpected:
            raise RuntimeError(
                f"{weights}: {len(missing)} missing / {len(unexpected)} unexpected "
                "keys -- refusing to use a partially-loaded model")
    model.set_config("active_outputs", {"energy", "forces", "stress"})
    return model


def trainable_patterns(model: MACEWrapper, mode: str) -> tuple[str, ...]:
    """fnmatch globs for the parameters ``mode`` leaves trainable.

    Derived from the loaded model rather than hardcoded: MACE-MP-0b2 has two
    interaction blocks, but a model of another depth would silently train
    *nothing* against a constant ``interactions.1`` pattern.  ``main`` is the
    model key nvalchemi gives a single-model run.
    """
    if mode not in MODES:
        raise ValueError(f"unknown -mode {mode!r}; use one of {', '.join(MODES)}")
    if mode == "full":
        return ("main.model.*",)
    if mode == "readout":
        return ("main.model.readouts.*",)
    last = len(model.model.interactions) - 1
    return (f"main.model.interactions.{last}.*",
            f"main.model.products.{last}.*",
            "main.model.readouts.*")


def count_trainable(model, patterns) -> tuple[int, int]:
    trainable = sum(
        parameter.numel() for name, parameter in model.named_parameters()
        if any(fnmatch.fnmatchcase("main." + name, pattern) for pattern in patterns)
    )
    return trainable, sum(p.numel() for p in model.parameters())


# ── data ──────────────────────────────────────────────────────────────────────


def make_loader(data_dir: Path, split: str, batch_size: int, shuffle: bool,
                device: str = "cuda") -> DataLoader:
    dataset = InMemoryDataset(
        reader=AtomicDataZarrReader(str(Path(data_dir) / f"{split}.zarr")),
        device=device, skip_validation=True)
    return DataLoader(dataset, batch_size=batch_size, shuffle=shuffle, drop_last=False)


def store_has_stress(data_dir: Path, split: str = "train",
                     device: str = "cuda") -> bool:
    """Whether every structure in a store carries a stress tensor.

    Fixed-cell reference runs do not produce one -- a "fake NEB" job cannot
    relax the cell, and some outputs omit the tensor entirely.  Training with a
    stress term against a store that lacks it fails at the first batch, so the
    term is dropped instead, and said out loud.
    """
    info = Path(data_dir) / "split.json"
    if info.is_file():
        meta = json.loads(info.read_text()).get("meta") or {}
        if meta:
            return all(entry.get("has_stress", False) for entry in meta.values())
    loader = make_loader(data_dir, split, 1, False, device)
    try:
        return getattr(next(iter(loader)), "stress", None) is not None
    finally:
        loader.dataset.close()


# ── loss ──────────────────────────────────────────────────────────────────────


def build_loss(weights, with_stress: bool = True) -> ComposedLossFunction:
    components = [EnergyMSELoss(per_atom=True), ForceMSELoss(normalize_by_atom_count=True)]
    chosen = [weights[0], weights[1]]
    if with_stress:
        components.append(StressMSELoss())
        chosen.append(weights[2])
    # normalize_weights defaults to True and would rescale these to sum to 1,
    # undoing exactly what auto_balance solved for.
    return ComposedLossFunction(components, weights=chosen, normalize_weights=False)


def auto_balance(model, loader, neighbor_hook, n_batches: int = 8,
                 ratio: dict[str, float] | None = None,
                 with_stress: bool = True) -> tuple[tuple[float, ...], dict]:
    """Solve for the weights that give the intended contribution ratio at step 0.

    Raw energy, force and stress MSE terms differ by three to four orders of
    magnitude on near-equilibrium data, so hand-picked weights are wrong by
    orders of magnitude in one direction or the other.  Measure them once with
    unit weights, then solve.

    Pass a *deterministic* (unshuffled) loader: the weights become part of the
    run configuration and must not depend on shuffle order.
    """
    ratio = ratio or DEFAULT_RATIO
    names = list(TERMS if with_stress else TERMS[:2])
    probe = build_loss((1.0, 1.0, 1.0), with_stress=with_stress)
    totals = dict.fromkeys(names, 0.0)
    seen = 0
    for position, batch in enumerate(loader):
        if position >= n_batches:
            break
        neighbor_hook._rebuild(batch)
        predictions = default_training_fn(model, batch)
        targets = assemble_loss_targets(probe, predictions, batch)
        # batch= is required: the per-atom terms read num_nodes_per_graph from it
        out = probe(predictions, targets, batch=batch)
        for key, value in zip(names, out["per_component_unweighted"].values()):
            totals[key] += float(value.detach())
        seen += 1

    raw = {key: value / max(seen, 1) for key, value in totals.items()}
    weights = {key: ratio[key] / max(raw[key], 1e-30) for key in names}
    scale = sum(weights[key] * raw[key] for key in names)   # initial total loss == 1
    weights = {key: value / scale for key, value in weights.items()}
    return tuple(weights[key] for key in names), raw


# ── reporting ─────────────────────────────────────────────────────────────────


def validation_scalars(ctx, stage):
    """Flatten ``ctx.validation`` into scalars the reporters will emit.

    Validation metrics have no extractor in ``collect_scalars``, so without this
    the dashboard shows *training* loss only -- the wrong curve to watch when
    overfitting is the risk.
    """
    from collections.abc import Mapping

    validation = getattr(ctx, "validation", None)
    if not validation:
        return None                     # every non-validation stage
    flat: dict[str, float] = {}

    def walk(node, prefix: str = "") -> None:
        for key, value in node.items():
            if isinstance(value, Mapping):
                walk(value, f"{prefix}{key}/")
            elif torch.is_tensor(value):
                if value.numel() == 1:
                    flat[f"{prefix}{key}"] = float(value)
            elif isinstance(value, bool):
                continue
            elif isinstance(value, (int, float)):
                flat[f"{prefix}{key}"] = float(value)

    walk(validation)
    return flat or None


def build_reporters(kind: str, out: Path) -> list:
    """``kind`` is one of rich | tb | both | none.

    Validation fires at epoch end, so any reporting ``frequency > 1`` gates it
    out; and two orchestrators sharing reporter instances clobber each other.
    One orchestrator, both stages, ``frequency=1``.
    """
    if kind == "none":
        return []
    sinks = []
    if kind in ("rich", "both"):
        # plot_keys=[] / max_plots=0: the Rich plot canvas calls plotext.clf(),
        # removed in plotext 6.0.0.  The metrics table still renders.
        sinks.append(RichReporter(layout="training", refresh_per_second=2.0,
                                  plot_keys=[], max_plots=0,
                                  custom_scalars={"validation": validation_scalars}))
    if kind in ("tb", "both"):
        try:
            sinks.append(TensorBoardReporter(
                str(Path(out) / "tensorboard"),
                custom_scalars={"validation": validation_scalars}))
        except Exception as exc:        # optional dependency
            print(f"note: TensorBoard disabled ({exc.__class__.__name__}); "
                  "pip install tensorboard to enable")
    if not sinks:
        return []
    # error_policy="warn": a reporter must never take down a long training run
    return [ReportingOrchestrator(sinks, stages={"AFTER_OPTIMIZER_STEP",
                                                 "AFTER_VALIDATION"},
                                  frequency=1, error_policy="warn")]


# ── the run ───────────────────────────────────────────────────────────────────


def prepare_checkpoint_dir(out: Path, force: bool) -> None:
    """Make the checkpoint directory usable *before* training starts.

    nvalchemi's CheckpointHook refuses to write into a directory whose stored
    spec disagrees with the run being saved (a different scheduler ``T_max``,
    say) -- and it raises at ``close()``, after the training has already run.
    Catching it here turns a lost multi-hour run into an immediate error.
    """
    checkpoints = Path(out) / "checkpoints"
    if not checkpoints.exists():
        return
    if not force:
        raise SystemExit(
            f"Error: {checkpoints} already exists. Training would run to "
            "completion and then fail if its stored spec disagrees with this "
            "run.\n       Remove it, choose another -out, or use -force.")
    shutil.rmtree(checkpoints)


def finetune(data_dir: Path, out: Path, *, steps: int = DEFAULT_STEPS,
             epochs: int | None = None, batch_size: int = 8,
             mode: str = DEFAULT_MODE, lr: float | None = None,
             weight_decay: float = 1e-6, ema_decay: float = 0.999,
             validate: bool = True, checkpoint: str = "medium-0b2",
             reporter: str = "both", with_stress: bool = True,
             balance_batches: int = 8, device: str = "cuda",
             force: bool = False, provenance: dict | None = None,
             say=print) -> Path:
    """Run one fine-tuning job; returns the path of the saved checkpoint.

    ``steps`` is the budget.  ``epochs`` overrides it only when a caller really
    wants a fixed number of passes; the epoch count is otherwise derived from
    the training-set size, so that budgets stay comparable across sampling
    settings.
    """
    data_dir, out = Path(data_dir), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    prepare_checkpoint_dir(out, force)
    lr = lr if lr is not None else (1e-4 if mode == "full" else 3e-4)

    if with_stress and not store_has_stress(data_dir, "train", device):
        say("note: no stress in the reference data -- training on energy and "
            "forces only (a fixed-cell reference run cannot supply stress)")
        with_stress = False

    model = load_mace(checkpoint, device=device)
    patterns = trainable_patterns(model, mode)
    cutoff = float(model.model.r_max)
    neighbor_hook = NeighborListHook(NeighborConfig(cutoff=cutoff),
                                     stage=TrainingStage.BEFORE_FORWARD)
    trainable, total = count_trainable(model, patterns)
    say(f"  {checkpoint}: r_max={cutoff}, {total / 1e6:.2f}M parameters; "
        f"mode={mode} -> {trainable / 1e6:.2f}M trainable "
        f"({100 * trainable / total:.1f}%)")

    train_loader = make_loader(data_dir, "train", batch_size, True, device)
    val_loader = (make_loader(data_dir, "val", batch_size, False, device)
                  if validate and (data_dir / "val.zarr").exists() else None)
    steps_per_epoch = len(train_loader)
    if epochs is None:
        epochs = max(1, round(steps / max(steps_per_epoch, 1)))
    total_steps = steps_per_epoch * epochs
    say(f"  train {len(train_loader.dataset)} frames / {steps_per_epoch} steps "
        f"per epoch -> {epochs} epochs, {total_steps} optimizer steps "
        f"(budget {steps})")

    probe = make_loader(data_dir, "train", batch_size, False, device)  # deterministic
    weights, raw = auto_balance(model, probe, neighbor_hook, balance_batches,
                                with_stress=with_stress)
    probe.dataset.close()
    say("  loss auto-balance:")
    for name, weight, value in zip(TERMS, weights, raw.values()):
        say(f"    {name:7s} raw {value:12.6e} -> weight {weight:12.4e}  "
            f"(contribution {weight * value:.3f})")
    loss_fn = build_loss(weights, with_stress=with_stress)

    (out / "config.json").write_text(json.dumps(
        {"checkpoint": checkpoint, "mode": mode, "patterns": list(patterns),
         "epochs": epochs, "step_budget": steps, "total_steps": total_steps,
         "batch_size": batch_size, "lr": lr, "weight_decay": weight_decay,
         "ema_decay": ema_decay, "with_stress": with_stress,
         "loss_weights": dict(zip(TERMS, weights)),
         "trainable_params": trainable, "total_params": total,
         "steps_per_epoch": steps_per_epoch,
         "validated": val_loader is not None,
         # which bytes the run actually started from: a floating model name
         # resolves through MACE's cache to whatever is there today
         "provenance": provenance or {}},
        indent=1) + "\n")

    strategy = FineTuningStrategy(
        models=model,
        devices=[torch.device(device)],     # defaults to CPU; must be explicit
        trainable_patterns=patterns,
        optimizer_configs=OptimizerConfig(
            optimizer_cls=torch.optim.AdamW,
            optimizer_kwargs={"lr": lr, "weight_decay": weight_decay},
            # schedulers step per optimizer step, so T_max is sized in steps
            scheduler_cls=torch.optim.lr_scheduler.CosineAnnealingLR,
            scheduler_kwargs={"T_max": total_steps, "eta_min": lr * 0.01},
        ),
        training_fn=default_training_fn,
        loss_fn=loss_fn,
        validation_config=(ValidationConfig(validation_data=val_loader,
                                            every_n_epochs=1)
                           if val_loader is not None else None),
        hooks=[neighbor_hook, EMAHook(decay=ema_decay),
               *build_reporters(reporter, out),
               CheckpointHook(str(out / "checkpoints"), epoch_interval=epochs)],
        num_epochs=epochs,
    )
    strategy.run(train_loader)
    train_loader.dataset.close()
    if val_loader is not None:
        val_loader.dataset.close()
    saved = out / "checkpoints/models/main/checkpoints/0.pt"
    say(f"  trained weights -> {saved}")
    return saved
