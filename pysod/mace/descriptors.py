"""Frozen MACE descriptors.

Shared by sod_mace_trainlocal, which fits a readout on them, and
sod_mace_confselect, which uses them only to compare environments.

A pretrained MACE foundation model is used here purely as a feature extractor:
its weights are never touched, and what comes out is the rotation-invariant part
of every atom's node features from every message-passing layer, concatenated.
That is a supported, documented MACE API -- ``get_descriptors`` -- returning a
detached NumPy array, which is all a frozen readout needs.

This module deliberately does *not* go through ``pysod/mace_backend.py``.  That
one is built on NVIDIA ALCHEMI for batched energies and FIRE2 relaxation, and
dragging ``nvalchemi`` in as a hard dependency of a descriptor extractor would
buy nothing.  MACE's own calculator is enough, and keeps this tool installable
with ``torch``, ``ase`` and ``mace-torch`` alone.

Two invariants are enforced rather than assumed:

* the descriptor width ``D`` is read from the array MACE returns, never computed
  from a channel count times a layer count -- the documented formula has been
  right for the standard models and is not a promise;
* every element in every processed structure must be one the checkpoint knows,
  including elements carrying no labels, since they still shape the environment
  of the atoms that do.
"""

from __future__ import annotations

from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Iterator

from pysod.structures import TrainLocalError, sha256_file

DEFAULT_MODEL = "medium-0b2"
DEFAULT_DTYPE = "float64"


@contextmanager
def default_dtype(dtype: str):
    """Hold torch's global default dtype for the duration, then put it back.

    ``mace.calculators.MACECalculator`` calls ``torch.set_default_dtype()`` in
    its constructor: a process-wide side effect that outlives the calculator.
    These descriptors are float64 on purpose, so a session that extracts them
    and *then* does something float32 -- fine-tuning through nvalchemi, whose
    data pipeline is float32 throughout -- would build a model emitting float64
    energies against float32 targets and die inside the loss function, a long
    way from the cause.  Nothing outside this module should be able to tell
    which precision the extractor works in, so it owns the setting only while
    it is using it.
    """
    import torch

    previous = torch.get_default_dtype()
    torch.set_default_dtype(getattr(torch, dtype))
    try:
        yield
    finally:
        torch.set_default_dtype(previous)


# ── checkpoint identity ───────────────────────────────────────────────────────


@dataclass(frozen=True)
class CheckpointRef:
    """Which bytes were used, not merely which name was typed.

    A floating name such as ``medium`` resolves through MACE's cache to whatever
    is there today, and a local path can hold different bytes after a retrain.
    Neither reproduces a saved predictor, so the digest travels with the model.
    """

    source: str          # what the user asked for: a name or a path
    path: Path           # where the bytes actually are
    digest: str
    size: int

    def describe(self) -> str:
        return f"{self.source} ({self.path}, sha256 {self.digest[:12]}…)"


def supported_model_names() -> list[str]:
    from mace.calculators import foundations_models

    return list(foundations_models.mace_mp_urls)


def resolve_checkpoint(
    model: str | None = None, checkpoint: str | Path | None = None
) -> CheckpointRef:
    """Resolve a foundation-model name or an explicit path to concrete bytes.

    An explicit checkpoint wins over a name, matching ``sod_mace_run.sh``.  An
    unrecognised name is an error here rather than in MACE, which treats an
    unknown string as a download URL and would fail much later and less clearly.
    """
    if checkpoint:
        path = Path(checkpoint).expanduser().resolve()
        if not path.is_file():
            raise TrainLocalError(f"checkpoint not found: {path}")
        return CheckpointRef(
            source=str(checkpoint),
            path=path,
            digest=sha256_file(path),
            size=path.stat().st_size,
        )

    name = model or DEFAULT_MODEL
    names = supported_model_names()
    if name not in names:
        raise TrainLocalError(
            f"unknown MACE foundation model {name!r}.\n"
            f"       Supported by mace-torch here: {', '.join(names)}.\n"
            "       Use -checkpoint PATH for a model of your own."
        )

    from mace.calculators import foundations_models

    try:
        resolved = Path(foundations_models.download_mace_mp_checkpoint(name)).resolve()
    except Exception as exc:
        raise TrainLocalError(
            f"could not obtain the {name!r} checkpoint: {exc}\n"
            "       It is downloaded on first use and cached under ~/.cache/mace;\n"
            "       with no network, pass a local one with -checkpoint PATH."
        ) from None
    if not resolved.is_file():
        raise TrainLocalError(f"MACE reported a checkpoint that is not there: {resolved}")
    return CheckpointRef(
        source=name,
        path=resolved,
        digest=sha256_file(resolved),
        size=resolved.stat().st_size,
    )


# ── device ────────────────────────────────────────────────────────────────────


def resolve_device(requested: str = "auto") -> str:
    """Settle 'auto' now and record the answer; a GPU is an accelerator, not a need."""
    import torch

    if requested == "auto":
        return "cuda" if torch.cuda.is_available() else "cpu"
    if requested == "cuda" and not torch.cuda.is_available():
        raise TrainLocalError(
            "device cuda requested but no CUDA device is visible. Use -device cpu."
        )
    if requested not in ("cuda", "cpu"):
        raise TrainLocalError(f"unknown device {requested!r}; use cuda, cpu or auto.")
    return requested


# ── extractor ─────────────────────────────────────────────────────────────────


class Extractor:
    """A loaded, frozen MACE checkpoint that turns structures into descriptors."""

    def __init__(self, calculator, checkpoint: CheckpointRef, device: str, dtype: str):
        self.calculator = calculator
        self.checkpoint = checkpoint
        self.device = device
        self.dtype = dtype
        self.deterministic = True
        self._dim: int | None = None

        model = calculator.models[0]
        self.elements = frozenset(int(z) for z in model.atomic_numbers)
        self.num_interactions = int(model.num_interactions)

    @property
    def dim(self) -> int:
        if self._dim is None:
            raise TrainLocalError(
                "descriptor width is not known until the first structure is processed"
            )
        return self._dim

    def check_elements(self, numbers: Iterable[int], source: str) -> None:
        """Every element must be representable, labelled or not.

        An unlabelled neighbour still enters the message passing that produces a
        labelled atom's descriptor, so a checkpoint that cannot represent it
        cannot describe the labelled atom either.
        """
        from ase.data import chemical_symbols

        missing = sorted({int(z) for z in numbers} - self.elements)
        if missing:
            names = ", ".join(f"{chemical_symbols[z]} (Z={z})" for z in missing)
            raise TrainLocalError(
                f"{source}: the checkpoint does not support {names}.\n"
                f"       Checkpoint: {self.checkpoint.describe()}\n"
                "       Every element in the structure needs support, including "
                "ones carrying no labels:\n"
                "       they shape the environment of the atoms that do."
            )

    def descriptors(self, atoms, source: str):
        """Invariant descriptors for one structure: ``(n_atoms, D)``, float64.

        The full periodic structure goes in.  Slicing to labelled or
        target-element rows happens afterwards, in the caller -- never by
        cutting a cluster out of the cell first.
        """
        import numpy as np

        self.check_elements(atoms.get_atomic_numbers(), source)
        try:
            with default_dtype(self.dtype):
                values = self.calculator.get_descriptors(atoms, invariants_only=True)
        except NotImplementedError as exc:
            raise TrainLocalError(
                f"this checkpoint does not expose descriptors: {exc}\n"
                f"       Checkpoint: {self.checkpoint.describe()}\n"
                "       sod_mace_trainlocal needs a MACE model, not a wrapper or "
                "committee."
            ) from None
        except Exception as exc:
            raise TrainLocalError(
                f"{source}: MACE descriptor extraction failed: {exc}"
            ) from None

        if isinstance(values, list):
            raise TrainLocalError(
                "the checkpoint loaded as a committee of models, whose feature "
                "coordinates need not be aligned.\n"
                "       Supply a single MACE checkpoint."
            )
        values = np.asarray(values, dtype=np.float64)
        if values.ndim != 2 or values.shape[0] != len(atoms):
            raise TrainLocalError(
                f"{source}: expected one descriptor row per atom, got shape "
                f"{values.shape} for {len(atoms)} atoms."
            )
        if not np.isfinite(values).all():
            raise TrainLocalError(f"{source}: descriptors contain non-finite values.")

        width = int(values.shape[1])
        if self._dim is None:
            self._dim = width
        elif width != self._dim:
            raise TrainLocalError(
                f"{source}: descriptor width changed from {self._dim} to {width}.\n"
                "       Every configuration must yield the same feature space."
            )
        return values



def make_deterministic(device: str) -> bool:
    """Ask torch for reproducible kernels.  Returns whether it was applied.

    Without this, repeated CUDA runs over the same structure return descriptors
    differing by about 1 part in 1e15 -- physically nothing, but enough to move
    every fitted coefficient in its last bits and so to change the model
    identifier stamped into every prediction file.  Two identical training runs
    should be identical.  There is no training on the GPU here, only forward
    passes, so determinism costs essentially nothing.

    ``warn_only`` keeps an operation without a deterministic implementation a
    warning rather than a crash: reproducibility then degrades to that 1e-15
    level, which is the status quo, and is recorded in the bundle either way.
    """
    import os

    import torch

    if device != "cuda":
        return True
    # cuBLAS reads this when its handle is created, so it must be set before the
    # first matmul on the device.
    os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
    try:
        torch.use_deterministic_algorithms(True, warn_only=True)
    except Exception:
        return False
    return True


def load_extractor(
    checkpoint: CheckpointRef, device: str = "cpu", dtype: str = DEFAULT_DTYPE
) -> Extractor:
    """Load a checkpoint for evaluation only.

    float64 by default: these descriptors are fitted once and then have to be
    reproducible from a saved bundle in a later session, and the cost of double
    precision is negligible next to the readout it feeds.
    """
    from mace.calculators import MACECalculator

    deterministic = make_deterministic(device)

    try:
        with default_dtype(dtype):
            calculator = MACECalculator(
                model_paths=str(checkpoint.path), device=device, default_dtype=dtype
            )
    except Exception as exc:
        raise TrainLocalError(
            f"could not load the MACE checkpoint {checkpoint.path}: {exc}"
        ) from None

    if getattr(calculator, "model_type", "MACE") != "MACE":
        raise TrainLocalError(
            f"checkpoint {checkpoint.path} is a {calculator.model_type} model; "
            "descriptors need a MACE model."
        )
    for model in calculator.models:
        model.eval()
    extractor = Extractor(calculator, checkpoint, device, dtype)
    extractor.deterministic = deterministic
    return extractor


def iter_descriptors(extractor: Extractor, items) -> Iterator[tuple[object, object]]:
    """Stream ``(item, descriptors)`` one structure at a time.

    A level can hold thousands of configurations, and the caller keeps only the
    rows it needs from each -- the labelled ones while training, one
    configuration's worth while predicting.  Nothing here accumulates.
    """
    for item, atoms, source in items:
        yield item, extractor.descriptors(atoms, source)
