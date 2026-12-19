"""Cross-validate a CE and export a final fit using native SOD energies."""

from dataclasses import asdict, dataclass
from hashlib import sha256
import json
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryDirectory

import numpy as np

from ..paths import check_reusable, find_project_root, signature_of
from .data import CEFitError, scan
from .features import evaluate_features, evaluate_model
from .solver import RankDeficientError, fit


@dataclass(frozen=True)
class FitRun:
    report: Path
    predictions: Path
    manifest: Path
    model: Path | None = None
    reused: bool = False


def _write_atomic(path, content):
    with NamedTemporaryFile(dir=path.parent, prefix=f".{path.name}.", delete=False) as handle:
        staged = Path(handle.name)
        try:
            handle.write(content.encode())
            handle.close()
            staged.replace(path)
        finally:
            staged.unlink(missing_ok=True)


def _digest(path):
    return sha256(path.read_bytes()).hexdigest()


def _scope(root, levels):
    if isinstance(levels, (Path, str)):
        level = Path(levels)
        return level if level.is_absolute() else root / level
    return root


def _folds(observations, k, seed):
    if not 2 <= k <= len(observations):
        raise CEFitError(f"fold count must be between 2 and {len(observations)}")
    if seed < 0:
        raise CEFitError("fold seed must be nonnegative")
    rng = np.random.default_rng(seed)
    assignment = np.empty(len(observations), dtype=int)
    offset = 0
    for level in sorted({row.level for row in observations}):
        indices = sorted((i for i, row in enumerate(observations) if row.level == level),
                         key=lambda i: (observations[i].energy, observations[i].index))
        # Each consecutive energy stratum is spread over distinct folds.
        # The rotating slots balance total fold sizes, including singleton levels.
        for start in range(0, len(indices), k):
            stratum = indices[start:start+k]
            slots = (offset + np.arange(len(stratum))) % k
            assignment[stratum] = rng.permutation(slots)
            offset += len(stratum)
    return assignment


def _settings(root, levels, ince, configs, offsets, weights, selected, ties, rcond, extra):
    scope = _scope(root, levels)
    if ince is None:
        local = scope / "INCE"
        ince = local if local.is_file() else root / "INCE"
    ince = Path(ince)
    if not ince.is_file():
        raise CEFitError(f"CE basis file not found: {ince}")
    if offsets not in ("absolute", "per-level") or weights not in ("uniform", "uncertainty"):
        raise CEFitError("expected absolute or per-level offsets and uniform or uncertainty weights")
    data = scan(root, levels, configs=configs)
    observations = data.require_observations()
    if weights == "uncertainty":
        missing = [f"{row.level}/c{row.index}" for row in observations if row.sigma is None]
        if missing:
            raise CEFitError("missing ERRORS uncertainties for " + ", ".join(missing))
    if offsets == "per-level" and selected is not None and set(selected) & {"constant", "point"}:
        raise CEFitError("per-level offsets require interaction columns only")
    rows = [asdict(row) for row in observations]
    if weights == "uniform":
        for row in rows:
            del row["sigma"]
    signature = signature_of(
        root, {row.level for row in observations}, schema=1,
        insod=_digest(root / "INSOD"), sgo=_digest(root / "SGO"), ince=_digest(ince),
        configs=_digest(Path(configs)) if configs is not None else None,
        observations=sha256(json.dumps(rows).encode()).hexdigest(),
        offsets=offsets, weights=weights, selected=list(selected) if selected is not None else None,
        ties=[(name, list(members)) for name, members in (ties or {}).items()],
        rcond=rcond, numpy=np.__version__, **extra)
    # Normalize tuples so a manifest loaded from JSON compares equal.
    return scope, ince, data, json.loads(json.dumps(signature))


def _paths(scope, command):
    output = scope / "cefit" / command
    return FitRun(output / "OUTCEFIT", output / "predictions.tsv", output / "manifest.json",
                  scope / "ce.model" if command == "train" else None)


def _files(run):
    return [run.report, run.predictions, *([run.model] if run.model is not None else [])]


def _reuse(run, signature, force):
    if not force and any(path.exists() for path in [run.manifest, *_files(run)]):
        record = json.loads(run.manifest.read_text()) if run.manifest.is_file() else {}
        check_reusable(run.manifest.parent, record.get("run_signature"), signature)
        if any(not path.is_file() or record.get("files", {}).get(path.name) != _digest(path)
               for path in _files(run)):
            raise CEFitError(f"incomplete or changed CE outputs in {run.manifest.parent}. Use -force to replace.")
        return FitRun(run.report, run.predictions, run.manifest, run.model, reused=True)
    return None


def _inputs(root, ince, data, offsets, weights, selected, ties):
    batch = evaluate_features(root, data, ince)
    if offsets == "per-level" and selected is None:
        selected = [orbit.id for orbit in batch.orbits if orbit.order >= 2]
    design, names = batch.design_matrix(data.n_cells, selected=selected, ties=ties)
    labels = np.array([row.energy for row in data.observations]) / data.n_cells
    sigma = None
    if weights == "uncertainty":
        sigma = np.array([row.sigma for row in data.observations]) / data.n_cells
    levels = np.array([row.level for row in data.observations])
    groups = levels if offsets == "per-level" else None
    return batch, design, names, labels, sigma, levels, groups


def _summary(labels, predicted, levels):
    lines = ["Errors in meV per parent cell", "Scope\tScored\tMAE\tRMSE"]
    for name, mask in [("all", np.ones(len(levels), dtype=bool)),
                       *((level, levels == level) for level in sorted(set(levels)))]:
        residual = (predicted[mask] - labels[mask]) * 1000
        residual = residual[np.isfinite(residual)]
        mean = f"{np.mean(abs(residual)):.6g}\t{np.sqrt(np.mean(residual**2)):.6g}" if residual.size else "NA\tNA"
        lines.append(f"{name}\t{residual.size}\t{mean}")
    return "\n".join(lines)


def _table(data, predicted, hamiltonian, folds=None):
    lines = ["level\tindex\tfold\tobserved_eV_per_parent_cell\tpredicted_eV_per_parent_cell\t"
             "hamiltonian_eV_per_parent_cell"]
    for i, row in enumerate(data.observations):
        fold = "-" if folds is None else str(folds[i]+1)
        value = f"{predicted[i]:.17g}" if np.isfinite(predicted[i]) else "NA"
        lines.append(f"{row.level}\t{row.index}\t{fold}\t{row.energy/data.n_cells:.17g}\t"
                     f"{value}\t{hamiltonian[i]:.17g}")
    return "\n".join(lines)+"\n"


def _publish(run, signature, report, predictions, details, model=None):
    artifacts = {run.report: report, run.predictions: predictions}
    if run.model is not None:
        artifacts[run.model] = model
    manifest = {"run_signature": signature,
                "files": {path.name: sha256(text.encode()).hexdigest() for path, text in artifacts.items()},
                **details}
    manifest_text = json.dumps(manifest, indent=2, allow_nan=False)+"\n"
    run.manifest.parent.mkdir(parents=True, exist_ok=True)
    for path, text in artifacts.items():
        _write_atomic(path, text)
    _write_atomic(run.manifest, manifest_text)
    return run


def crossval(root=".", levels=None, *, ince=None, configs=None, offsets="absolute", weights="uniform",
             selected=None, ties=None, rcond=None, folds=5, seed=0, force=False):
    """Fit each training fold and report out-of-fold predictions."""
    root = find_project_root(root)
    scope, ince, data, signature = _settings(
        root, levels, ince, configs, offsets, weights, selected, ties, rcond, {"folds": folds, "seed": seed})
    run = _paths(scope, "crossval")
    if reused := _reuse(run, signature, force):
        return reused
    assignment = _folds(data.observations, folds, seed)
    _, design, names, labels, sigma, level_names, groups = _inputs(
        root, ince, data, offsets, weights, selected, ties)
    predicted = np.full(len(labels), np.nan)
    hamiltonian = np.empty(len(labels))
    diagnostics = []
    for fold in range(folds):
        test = assignment == fold
        train_rows = ~test
        try:
            result = fit(design[train_rows], labels[train_rows], names,
                         sigma=None if sigma is None else sigma[train_rows],
                         groups=None if groups is None else groups[train_rows], rcond=rcond)
        except RankDeficientError as exc:
            raise CEFitError(f"training fold {fold+1}/{folds}: {exc}") from exc
        diagnostics.append({"fold": fold+1, "parameters": len(names),
                            "coefficients": dict(zip(names, result.coefficients.tolist())),
                            "singular_values": result.singular_values.tolist(),
                            "rank_threshold": result.threshold, "condition": result.condition,
                            "offsets": result.offsets})
        interaction = design[test] @ result.coefficients
        hamiltonian[test] = interaction
        predicted[test] = (interaction if groups is None else interaction +
                           [result.offsets.get(group, np.nan) for group in groups[test]])
    summary = f"CE {folds}-fold cross-validation ({offsets} reference)\n"
    if groups is not None:
        summary += "Predictions use offsets fitted from training rows. Unseen levels have no absolute score.\n"
    summary += _summary(labels, predicted, level_names)+"\n"
    if groups is not None:
        # Compare held-out configurations from the same fold and composition.
        actual_differences, model_differences, score_levels = [], [], []
        for level in sorted(set(level_names)):
            for fold in range(folds):
                members = np.flatnonzero((assignment == fold) & (level_names == level))
                if len(members) < 2:
                    continue
                anchor, *others = members
                actual_differences.extend(labels[others] - labels[anchor])
                model_differences.extend(hamiltonian[others] - hamiltonian[anchor])
                score_levels.extend([level]*len(others))
        summary += ("\nHeld-out within-level differences to the first member of each fold\n"
                    + _summary(np.array(actual_differences), np.array(model_differences),
                               np.array(score_levels))+"\n")
    return _publish(run, signature, summary, _table(data, predicted, hamiltonian, assignment),
                    {"columns": names, "fold_diagnostics": diagnostics})


def _model_text(data, batch, coefficients, offsets):
    orbit_records = [orbit for orbit in batch.orbits if orbit.order >= 2 and orbit.id in coefficients]
    lines = ["SOD_CE_MODEL 1", f"{data.parent} {data.substituent} {offsets}",
             f"{len(batch.basis)} {len(orbit_records)}"]
    lines.extend(" ".join(f"{value:.17g}" for value in row) for row in (*batch.lattice, *batch.basis))
    lines.append(f"{coefficients.get('constant', 0):.17g} {coefficients.get('point', 0):.17g}")
    for orbit in orbit_records:
        lines.append(f"{orbit.id} {orbit.order} {orbit.multiplicity} {coefficients[orbit.id]:.17g}")
        lines.extend(" ".join(map(str, row)) for row in orbit.orientations)
    return "\n".join(lines)+"\n"


def train(root=".", levels=None, *, ince=None, configs=None, offsets="absolute", weights="uniform",
          selected=None, ties=None, rcond=None, force=False):
    """Fit all selected rows and verify compiled reload before publishing a model."""
    root = find_project_root(root)
    scope, ince, data, signature = _settings(
        root, levels, ince, configs, offsets, weights, selected, ties, rcond, {})
    run = _paths(scope, "train")
    if reused := _reuse(run, signature, force):
        return reused
    batch, design, names, labels, sigma, level_names, groups = _inputs(
        root, ince, data, offsets, weights, selected, ties)
    result = fit(design, labels, names, sigma=sigma, groups=groups, rcond=rcond)
    hamiltonian = design @ result.coefficients
    predicted = (hamiltonian if groups is None else
                 hamiltonian + [result.offsets[group] for group in groups])
    coefficients = {}
    for name, value in zip(names, result.coefficients):
        for member in (ties or {}).get(name, (name,)):
            coefficients[member] = value
    model = _model_text(data, batch, coefficients, offsets)
    with TemporaryDirectory(prefix="sod-ce-model-") as scratch:
        staged = Path(scratch) / "ce.model"
        staged.write_text(model)
        compiled = evaluate_model(root, staged, data.observations)
        # Fortran sums the physical instances serially. Account for rounding
        # even when positive and negative terms give a near-zero energy.
        scale = sum(abs(coefficients.get(orbit.id, 0))*orbit.multiplicity for orbit in batch.orbits)
        if not np.allclose(np.asarray(compiled)/data.n_cells, hamiltonian,
                           rtol=1e-10, atol=1e-10*max(1, scale)):
            raise CEFitError("exported CE model disagrees with Python fitted energies")
    report = (f"CE final fit ({offsets} reference)\n"
              f"Configurations {len(labels)}, parameters {len(names)}, residual dof {result.residual_dof}\n"
              f"Condition estimate {result.condition:.6g}, rank threshold {result.threshold:.6g}\n"
              + _summary(labels, predicted, level_names)+"\n\nParameter\tECI/eV\tSE/eV\n")
    for i, (name, eci) in enumerate(zip(names, result.coefficients)):
        error = "NA" if result.covariance is None else f"{np.sqrt(result.covariance[i,i]):.9g}"
        report += f"{name}\t{eci:.17g}\t{error}\n"
    return _publish(run, signature, report, _table(data, predicted, hamiltonian),
                    {"columns": names, "coefficients": dict(zip(names, result.coefficients.tolist())),
                     "offsets": result.offsets, "singular_values": result.singular_values.tolist(),
                     "rank_threshold": result.threshold, "condition": result.condition,
                     "covariance": None if result.covariance is None else result.covariance.tolist(),
                     "residual_dof": result.residual_dof}, model)
