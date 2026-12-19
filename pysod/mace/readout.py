"""Readouts, preprocessing and grouped assessment for sod_mace_trainlocal.

One independent scalar readout is fitted per target element, on that element's
labelled atoms only, on top of frozen MACE descriptors.  The backbone is shared;
nothing else is.

The rule that shapes this whole module is that **the unit of independent
validation is a configuration, never an atom**.  A DFT calculation of a
site-resolved property returns a value for every target atom in that
configuration at once, so the moment a configuration is used for training, all
of its target atoms carry labels.  Those atoms share a calculation, a geometry
and a composition; splitting them across a train/test boundary would report an
error no user could reproduce on a configuration they had not already
calculated.  There is deliberately no option to split by atom.
"""

from __future__ import annotations

import contextlib
import math
import os
import random
from dataclasses import dataclass, field

import numpy as np

from pysod.structures import TrainLocalError

# Fitting a readout is thousands of small decompositions -- a few hundred rows by
# 256 columns -- and OpenBLAS handles those badly when it is allowed every core:
# on a 16-core machine the same work takes 0.08 s on up to 8 threads and 12 s on
# 16, a 150x cliff, in the SVD and the eigendecomposition alike.  The problem is
# too many threads for too little work, so the cap is on thread count rather than
# on any one routine.  Large problems keep some parallelism.
BLAS_THREAD_CAP = 8


@contextlib.contextmanager
def bounded_threads(limit: int = BLAS_THREAD_CAP):
    """Cap BLAS threads for the duration of a fit, if threadpoolctl is installed.

    An optional dependency, not a required one: without it everything still
    works, just slower on a machine with many cores.  scikit-learn pulls it in,
    so it is often already present.
    """
    try:
        from threadpoolctl import threadpool_limits
    except ImportError:
        yield
        return
    with threadpool_limits(limits=max(1, min(limit, os.cpu_count() or 1)), user_api="blas"):
        yield

ALPHA_GRID = (1e-6, 1e-4, 1e-2, 1.0, 1e2, 1e4)
FIXED_ALPHA = 1.0
MAX_OUTER_FOLDS = 5
MAX_INNER_FOLDS = 3

# Below this a column or a target carries no information and its scale is set to
# 1 rather than dividing by (almost) nothing.  Relative to the mean, so it means
# the same thing for shieldings in ppm and for binding energies in eV.
CONSTANT_TOL = 1e-12


# ── preprocessing ─────────────────────────────────────────────────────────────


@dataclass
class FeatureScaler:
    """Per-element feature standardiser, fitted on training rows only.

    Constant columns keep scale 1 instead of being dropped: dropping them would
    make the feature dimension depend on which atoms happened to be labelled,
    and a saved model has to describe a fixed feature space.
    """

    mean: np.ndarray
    scale: np.ndarray
    constant: np.ndarray

    @classmethod
    def fit(cls, X: np.ndarray) -> "FeatureScaler":
        X = np.asarray(X, dtype=np.float64)
        mean = X.mean(axis=0)
        scale = X.std(axis=0)
        constant = scale <= CONSTANT_TOL * np.maximum(1.0, np.abs(mean))
        scale = np.where(constant, 1.0, scale)
        return cls(mean=mean, scale=scale, constant=constant)

    def transform(self, X: np.ndarray) -> np.ndarray:
        return (np.asarray(X, dtype=np.float64) - self.mean) / self.scale


@dataclass
class TargetScaler:
    """Target standardiser, fitted on labelled training targets only."""

    mean: float
    scale: float
    degenerate: bool

    @classmethod
    def fit(cls, y: np.ndarray) -> "TargetScaler":
        y = np.asarray(y, dtype=np.float64)
        mean = float(y.mean())
        scale = float(y.std())
        degenerate = scale <= CONSTANT_TOL * max(1.0, abs(mean))
        return cls(mean=mean, scale=1.0 if degenerate else scale, degenerate=degenerate)

    def transform(self, y: np.ndarray) -> np.ndarray:
        return (np.asarray(y, dtype=np.float64) - self.mean) / self.scale

    def inverse(self, y: np.ndarray) -> np.ndarray:
        return np.asarray(y, dtype=np.float64) * self.scale + self.mean


# ── ridge ─────────────────────────────────────────────────────────────────────


@dataclass
class RidgeReadout:
    """Linear readout with L2 penalty on the coefficients and a free intercept.

    Solved in closed form from the SVD, which stays exact and stable when the
    descriptor width exceeds the number of labels -- the normal case here, with
    256 channels and possibly a few dozen labelled atoms.  Descriptors are never
    discarded merely because D > N: that is what the penalty is for.

    The intercept is unpenalised, matching the conventional definition (and
    scikit-learn's ``Ridge(fit_intercept=True)``, against which the regression
    test checks this).
    """

    coef: np.ndarray
    intercept: float
    alpha: float
    kind: str = "ridge"

    @classmethod
    def fit(cls, X: np.ndarray, y: np.ndarray, alpha: float) -> "RidgeReadout":
        X = np.asarray(X, dtype=np.float64)
        y = np.asarray(y, dtype=np.float64)
        if alpha < 0:
            raise TrainLocalError(f"ridge alpha must be non-negative, got {alpha}")
        x_mean = X.mean(axis=0)
        y_mean = float(y.mean())
        Xc = X - x_mean
        yc = y - y_mean

        u, s, vt = np.linalg.svd(Xc, full_matrices=False)
        filt = s / (s * s + alpha)
        coef = vt.T @ (filt * (u.T @ yc))
        return cls(coef=coef, intercept=y_mean - float(x_mean @ coef), alpha=float(alpha))

    def predict(self, X: np.ndarray) -> np.ndarray:
        return np.asarray(X, dtype=np.float64) @ self.coef + self.intercept


@dataclass
class MeanReadout:
    """Predict the training mean.  The baseline every readout has to beat."""

    intercept: float = 0.0
    kind: str = "mean"

    @classmethod
    def fit(cls, X: np.ndarray, y: np.ndarray) -> "MeanReadout":
        return cls(intercept=float(np.asarray(y, dtype=np.float64).mean()))

    def predict(self, X: np.ndarray) -> np.ndarray:
        return np.full(len(X), self.intercept, dtype=np.float64)


# ── one element's fitted model ────────────────────────────────────────────────


@dataclass
class ElementModel:
    """Preprocessing and readout kept together, as they must be to be reusable."""

    element: str
    features: FeatureScaler
    target: TargetScaler
    readout: object
    hyperparameters: dict = field(default_factory=dict)

    def predict(self, X: np.ndarray) -> np.ndarray:
        """Raw descriptors in, values in the property's own units out."""
        return self.target.inverse(self.readout.predict(self.features.transform(X)))


def fit_element(
    element: str, X: np.ndarray, y: np.ndarray, *, alpha: float = FIXED_ALPHA,
    kind: str = "ridge",
) -> ElementModel:
    """Fit preprocessing and a readout on exactly the rows given, and nothing else."""
    features = FeatureScaler.fit(X)
    target = TargetScaler.fit(y)
    Xs = features.transform(X)
    ys = target.transform(y)
    if kind == "mean":
        readout = MeanReadout.fit(Xs, ys)
        hyper: dict = {}
    elif kind == "ridge":
        readout = RidgeReadout.fit(Xs, ys, alpha)
        hyper = {"alpha": float(alpha)}
    else:
        raise TrainLocalError(f"unknown readout type {kind!r}")
    return ElementModel(
        element=element, features=features, target=target,
        readout=readout, hyperparameters=hyper,
    )


# ── grouped folds ─────────────────────────────────────────────────────────────


def assign_folds(groups, n_folds: int, seed: int) -> dict[str, int]:
    """Deal distinct groups round-robin into folds, deterministically.

    Written out rather than delegated to a library's ``GroupKFold``: which
    shuffle arguments that accepts has changed between versions, and the split
    a saved run records has to be reproducible from the seed alone.
    """
    unique = sorted(set(groups))
    if n_folds < 2:
        raise TrainLocalError(f"need at least 2 folds, got {n_folds}")
    if len(unique) < n_folds:
        raise TrainLocalError(
            f"{len(unique)} groups cannot be split into {n_folds} folds"
        )
    shuffled = list(unique)
    random.Random(seed).shuffle(shuffled)
    return {group: index % n_folds for index, group in enumerate(shuffled)}


def fold_count(n_groups: int, cap: int) -> int:
    return max(2, min(cap, n_groups))


# ── metrics ───────────────────────────────────────────────────────────────────


def _finite(value: float) -> float | None:
    return float(value) if math.isfinite(value) else None


def error_metrics(truth, prediction) -> dict:
    """MAE, RMSE and R² in the property's own units.

    RMSE is computed from the pooled squared residuals, never as a mean of fold
    RMSEs -- those differ, and only the pooled one is the RMSE of the
    predictions actually made.  R² is reported as unavailable when the truth has
    no variance, rather than as a number that means nothing.
    """
    truth = np.asarray(truth, dtype=np.float64)
    prediction = np.asarray(prediction, dtype=np.float64)
    if truth.size == 0:
        return {"n": 0, "mae": None, "rmse": None, "r2": None}
    residual = prediction - truth
    ss_tot = float(((truth - truth.mean()) ** 2).sum())
    ss_res = float((residual ** 2).sum())
    return {
        "n": int(truth.size),
        "mae": _finite(np.abs(residual).mean()),
        "rmse": _finite(math.sqrt(ss_res / truth.size)),
        "r2": _finite(1.0 - ss_res / ss_tot) if ss_tot > 0 else None,
    }


def per_configuration_mae(rels, truth, prediction) -> tuple[dict[str, float], float | None]:
    """MAE within each configuration, and the unweighted mean of those.

    Pooled atom-weighted metrics let a configuration with many target atoms
    dominate; the macro-average over configurations weighs each calculation
    equally.  Both are reported, because they answer different questions.
    """
    truth = np.asarray(truth, dtype=np.float64)
    prediction = np.asarray(prediction, dtype=np.float64)
    per: dict[str, list[float]] = {}
    for rel, t, p in zip(rels, truth, prediction):
        per.setdefault(rel, []).append(abs(p - t))
    table = {rel: float(np.mean(values)) for rel, values in sorted(per.items())}
    macro = float(np.mean(list(table.values()))) if table else None
    return table, macro


# ── grouped assessment ────────────────────────────────────────────────────────


@dataclass
class Prediction:
    """One predicted atom, tagged with how the prediction was obtained.

    ``role`` keeps the three kinds apart, because conflating them is the easiest
    way to overstate a model: ``outer_cv`` and ``fixed_parameter_cv`` are
    held-out, ``training_fit`` is the production model re-predicting its own
    training data, and ``prediction`` is an atom that never had a label.
    """

    rel: str
    group: str
    atom_index: int
    symbol: str
    prediction: float
    truth: float | None = None
    fold: int | None = None
    role: str = "prediction"


@dataclass
class ElementResult:
    element: str
    model: ElementModel
    validation: list[Prediction]
    baseline: list[Prediction]
    metrics: dict
    splits: dict
    notes: list[str] = field(default_factory=list)


def ridge_path(X: np.ndarray, y: np.ndarray, alphas) -> dict:
    """Every alpha from a single SVD.

    The decomposition does not depend on the penalty -- only the filter
    ``s / (s^2 + alpha)`` does -- so computing it once per fold instead of once
    per (fold, alpha) is exact and saves the factor of len(alphas).
    """
    X = np.asarray(X, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    x_mean = X.mean(axis=0)
    y_mean = float(y.mean())
    u, s, vt = np.linalg.svd(X - x_mean, full_matrices=False)
    projected = u.T @ (y - y_mean)
    readouts = {}
    for alpha in alphas:
        coef = vt.T @ ((s / (s * s + alpha)) * projected)
        readouts[alpha] = RidgeReadout(
            coef=coef, intercept=y_mean - float(x_mean @ coef), alpha=float(alpha)
        )
    return readouts


def _out_of_fold_path(X, y, groups, fold_of, alphas, element):
    """Out-of-fold predictions for every alpha, preprocessing refitted per fold."""
    folds = np.array([fold_of[g] for g in groups])
    out = {alpha: np.empty(len(y), dtype=np.float64) for alpha in alphas}
    for fold in sorted(set(folds.tolist())):
        test = folds == fold
        train = ~test
        features = FeatureScaler.fit(X[train])
        target = TargetScaler.fit(y[train])
        transformed = features.transform(X[test])
        for alpha, readout in ridge_path(
            features.transform(X[train]), target.transform(y[train]), alphas
        ).items():
            out[alpha][test] = target.inverse(readout.predict(transformed))
    return out


def _out_of_fold(X, y, groups, fold_of, alpha, element):
    """Out-of-fold predictions for one alpha. Kept for callers that want just one."""
    return _out_of_fold_path(X, y, groups, fold_of, [alpha], element)[alpha]


def select_alpha(X, y, groups, alphas, n_folds, seed, element):
    """Choose alpha by grouped cross-validation inside the data given.

    Called only with training data -- inside an outer split it never sees the
    outer held-out labels, and preprocessing is refitted for every inner fold.
    On an exact tie the larger alpha wins: more regularisation for the same
    measured error is the safer model.
    """
    fold_of = assign_folds(groups, n_folds, seed)
    ordered = sorted(alphas)
    predictions = _out_of_fold_path(X, y, groups, fold_of, ordered, element)
    best_alpha, best_error = None, math.inf
    scores = {}
    for alpha in ordered:
        error = float(np.mean((predictions[alpha] - y) ** 2))
        scores[alpha] = error
        if error <= best_error:
            best_alpha, best_error = alpha, error
    return float(best_alpha), scores


def assess_element(
    element: str,
    X: np.ndarray,
    y: np.ndarray,
    rels: list[str],
    groups: list[str],
    atom_indices: list[int],
    *,
    units: str,
    alpha_grid=ALPHA_GRID,
    fixed_alpha: float = FIXED_ALPHA,
    outer_folds: int = MAX_OUTER_FOLDS,
    inner_folds: int = MAX_INNER_FOLDS,
    seed: int = 42,
) -> ElementResult:
    """Assess one element's readout, then refit it on every label.

    The policy is data-dependent, in the number of *labelled groups* -- not
    labelled atoms, which is the number that flatters a small dataset:

    ==============  ===========================================================
    Groups          Assessment
    ==============  ===========================================================
    4 or more       Nested grouped CV: outer folds assess, inner folds tune
    2 or 3          Leave one group out, fixed hyperparameters, no tuning
    1               Training fit only; generalisation metrics unavailable
    ==============  ===========================================================
    """
    with bounded_threads():
        return _assess_element(
            element, X, y, rels, groups, atom_indices, units=units,
            alpha_grid=alpha_grid, fixed_alpha=fixed_alpha,
            outer_folds=outer_folds, inner_folds=inner_folds, seed=seed,
        )


def _assess_element(
    element, X, y, rels, groups, atom_indices, *, units,
    alpha_grid=ALPHA_GRID, fixed_alpha=FIXED_ALPHA,
    outer_folds=MAX_OUTER_FOLDS, inner_folds=MAX_INNER_FOLDS, seed=42,
):
    X = np.asarray(X, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    unique_groups = sorted(set(groups))
    n_groups = len(unique_groups)
    notes: list[str] = []

    def fit(rows_X, rows_y, *, setting, kind="ridge", tag=0):
        if kind == "mean":
            return fit_element(element, rows_X, rows_y, kind="mean")
        return fit_element(element, rows_X, rows_y, alpha=setting, kind="ridge")

    def tune(rows_X, rows_y, rows_groups, folds, tag):
        """Pick alpha inside training data only."""
        alpha, scores = select_alpha(
            rows_X, rows_y, rows_groups, alpha_grid, folds, seed + tag, element
        )
        return alpha, {"alpha_scores": {str(a): v for a, v in scores.items()}}

    validation: list[Prediction] = []
    baseline: list[Prediction] = []
    splits: dict = {"group_of_label": {}, "outer": {}, "inner": {}, "seed": seed}
    selected: dict = {}

    def record(index, value, fold, role, into):
        into.append(
            Prediction(
                rel=rels[index], group=groups[index], atom_index=atom_indices[index],
                symbol=element, prediction=float(value), truth=float(y[index]),
                fold=fold, role=role,
            )
        )

    if n_groups >= 4:
        kind, protocol = "outer_cv", "nested_grouped_cv"
        k_outer = fold_count(n_groups, outer_folds)
        outer_of = assign_folds(groups, k_outer, seed)
        splits["outer"] = dict(outer_of)
        folds = np.array([outer_of[g] for g in groups])
        chosen: list[float] = []
        for fold in range(k_outer):
            test = folds == fold
            train = ~test
            train_groups = [g for g, t in zip(groups, train) if t]
            n_train_groups = len(set(train_groups))
            if n_train_groups >= 2:
                k_inner = fold_count(n_train_groups, inner_folds)
                setting, detail = tune(
                    X[train], y[train], train_groups, k_inner, 1000 + fold
                )
                splits["inner"][str(fold)] = {
                    "folds": k_inner, "seed": seed + 1000 + fold, **detail
                }
            else:                                   # pragma: no cover - k>=4 excludes
                setting = fixed_alpha
            chosen.append(setting)

            model = fit(X[train], y[train], setting=setting, tag=fold)
            mean_model = fit(X[train], y[train], setting=None, kind="mean")
            for value, index in zip(model.predict(X[test]), np.flatnonzero(test)):
                record(index, value, fold, kind, validation)
            for value, index in zip(mean_model.predict(X[test]), np.flatnonzero(test)):
                record(index, value, fold, kind, baseline)
        selected["per_outer_fold"] = chosen

    elif n_groups >= 2:
        kind, protocol = "fixed_parameter_cv", "leave_one_group_out"
        k_outer = n_groups
        outer_of = {group: index for index, group in enumerate(unique_groups)}
        splits["outer"] = dict(outer_of)
        folds = np.array([outer_of[g] for g in groups])
        notes.append(
            f"only {n_groups} labelled groups: hyperparameter tuning is disabled "
            f"and alpha is fixed at {fixed_alpha}."
        )
        fixed = fixed_alpha
        for fold in range(k_outer):
            test = folds == fold
            train = ~test
            model = fit(X[train], y[train], setting=fixed, tag=fold)
            mean_model = fit(X[train], y[train], setting=None, kind="mean")
            for value, index in zip(model.predict(X[test]), np.flatnonzero(test)):
                record(index, value, fold, kind, validation)
            for value, index in zip(mean_model.predict(X[test]), np.flatnonzero(test)):
                record(index, value, fold, kind, baseline)

    else:
        kind, protocol = "training_only", "single_group"
        k_outer = 0
        splits["outer"] = {unique_groups[0]: 0}
        notes.append(
            "a single labelled group: nothing can be held out, so no "
            "generalisation metrics are reported. The training fit below "
            "describes how well the readout reproduces its own training data "
            "and is not evidence that environment dependence has been learned."
        )

    splits["group_of_label"] = {
        f"{rel}#{index}": group
        for rel, index, group in zip(rels, atom_indices, groups)
    }

    # Final settings are chosen inside all development labels, then everything is
    # refitted on all of them. These fitted predictions are kept apart from the
    # held-out ones above: a residual here is a fitted residual, not a result.
    if n_groups >= 2:
        k_final = fold_count(n_groups, outer_folds)
        final_setting, detail = tune(X, y, groups, k_final, 7)
        selected.update(detail)
        selected["selection_folds"] = k_final
    else:
        final_setting = fixed_alpha
        selected["selection_folds"] = 0
    selected["alpha"] = final_setting

    model = fit(X, y, setting=final_setting, tag=0)
    if model.target.degenerate:
        notes.append(
            "every training target is identical (or there is a single label), so "
            "the readout is a constant fit and the target scale was set to 1."
        )
    constant_columns = int(model.features.constant.sum())
    if constant_columns:
        notes.append(
            f"{constant_columns} of {X.shape[1]} descriptor columns are constant "
            "over this element's labelled atoms; they are kept with scale 1."
        )

    fitted = model.predict(X)
    truth = [p.truth for p in validation]
    predicted = [p.prediction for p in validation]
    config_mae, config_macro = per_configuration_mae(
        [p.rel for p in validation], truth, predicted
    )

    metrics = {
        "element": element,
        "units": units,
        "n_labels": int(len(y)),
        "n_configurations": len(set(rels)),
        "n_groups": n_groups,
        "descriptor_dim": int(X.shape[1]),
        "protocol": protocol,
        "assessment_kind": kind,
        "outer_folds": k_outer,
        "inner_folds": inner_folds if kind == "outer_cv" else None,
        "held_out": error_metrics(truth, predicted),
        "baseline_training_mean": error_metrics(
            [p.truth for p in baseline], [p.prediction for p in baseline]
        ),
        "configuration_mae_macro_average": config_macro,
        "configuration_mae": config_mae,
        "training_fit": error_metrics(y, fitted),
        "selected": selected,
        "readout": "ridge",
        "notes": notes,
    }
    return ElementResult(
        element=element, model=model, validation=validation,
        baseline=baseline, metrics=metrics, splits=splits, notes=notes,
    )


# ── saved bundle ──────────────────────────────────────────────────────────────

BUNDLE_FORMAT = "sod_mace_trainlocal/1"
BUNDLE_META = "bundle.json"
BUNDLE_ARRAYS = "readouts.npz"
BUNDLE_CHECKPOINT = "checkpoint.model"


@dataclass
class Bundle:
    """A saved scalar-property predictor.

    Not a potential.  It predicts one declared property, in one declared unit,
    under one reference convention, and must never be loaded as a newly trained
    energy/force model.
    """

    meta: dict
    models: dict
    directory: object = None

    @property
    def elements(self) -> list[str]:
        return sorted(self.models)

    @property
    def dim(self) -> int:
        return int(self.meta["descriptors"]["dim"])


def _arrays_of(models: dict) -> dict:
    """Flatten each element's transforms and readout into plain float64 arrays.

    Plain arrays rather than a pickled ``state_dict``: loading a saved model
    must not mean unpickling code, and this keeps prediction free of torch when
    the readout is a ridge.
    """
    arrays: dict = {}
    for element, model in sorted(models.items()):
        arrays[f"{element}::feature_mean"] = model.features.mean
        arrays[f"{element}::feature_scale"] = model.features.scale
        arrays[f"{element}::feature_constant"] = model.features.constant
        arrays[f"{element}::target_mean"] = np.array([model.target.mean])
        arrays[f"{element}::target_scale"] = np.array([model.target.scale])
        arrays[f"{element}::target_degenerate"] = np.array([model.target.degenerate])
        readout = model.readout
        arrays[f"{element}::readout_kind"] = np.array([readout.kind])
        if readout.kind == "ridge":
            arrays[f"{element}::ridge_coef"] = readout.coef
            arrays[f"{element}::ridge_intercept"] = np.array([readout.intercept])
            arrays[f"{element}::ridge_alpha"] = np.array([readout.alpha])
        elif readout.kind == "mean":
            arrays[f"{element}::mean_intercept"] = np.array([readout.intercept])
        else:                                       # pragma: no cover - guarded in fit
            raise TrainLocalError(f"cannot save readout of type {readout.kind!r}")
    return arrays


def model_identifier(property_name: str, models: dict) -> str:
    """A stable id: the same fitted numbers always give the same identifier.

    Derived from the fitted arrays rather than from a timestamp or a random
    draw, so re-running an identical fit is visibly identical, and any change to
    a coefficient changes the id that gets written into every ATOMDATA_PRED.
    """
    import hashlib

    digest = hashlib.sha256(property_name.encode())
    for key, value in sorted(_arrays_of(models).items()):
        digest.update(key.encode())
        digest.update(np.ascontiguousarray(value).tobytes())
    return f"trainlocal-{digest.hexdigest()[:16]}"


def save_bundle(directory, meta: dict, models: dict, *, checkpoint=None) -> dict:
    """Write a bundle atomically.

    Built in a sibling temporary directory and renamed into place, so an
    interrupted run cannot leave something that looks like a complete model.
    """
    import json
    import os
    import shutil
    import tempfile
    from pathlib import Path

    directory = Path(directory)
    meta = dict(meta)
    meta["format"] = BUNDLE_FORMAT
    meta["model_id"] = model_identifier(meta["property"]["name"], models)
    meta.setdefault("readout", {})["per_element"] = {
        element: dict(model.hyperparameters) for element, model in sorted(models.items())
    }
    meta["elements"] = dict(meta.get("elements", {}))
    meta["elements"]["trained"] = sorted(models)

    directory.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(dir=directory.parent, prefix=f".{directory.name}.tmp"))
    try:
        np.savez(staging / BUNDLE_ARRAYS, **_arrays_of(models))
        if checkpoint is not None:
            shutil.copy2(checkpoint, staging / BUNDLE_CHECKPOINT)
            meta["checkpoint"] = dict(meta["checkpoint"])
            meta["checkpoint"]["embedded"] = True
        (staging / BUNDLE_META).write_text(json.dumps(meta, indent=2, sort_keys=True) + "\n")
        os.replace(staging, directory)
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    return meta


def load_bundle(directory) -> Bundle:
    """Read a bundle back, checking it is one and that we can use it."""
    import json
    from pathlib import Path

    directory = Path(directory)
    meta_path = directory / BUNDLE_META
    if not meta_path.is_file():
        raise TrainLocalError(
            f"{directory} is not a sod_mace_trainlocal model directory "
            f"(no {BUNDLE_META})."
        )
    meta = json.loads(meta_path.read_text())
    if meta.get("format") != BUNDLE_FORMAT:
        raise TrainLocalError(
            f"{meta_path}: bundle format {meta.get('format')!r}, expected "
            f"{BUNDLE_FORMAT!r}."
        )

    with np.load(directory / BUNDLE_ARRAYS, allow_pickle=False) as data:
        arrays = {key: data[key] for key in data.files}

    models: dict = {}
    for element in meta["elements"]["trained"]:
        prefix = f"{element}::"
        kind = str(arrays[f"{prefix}readout_kind"][0])
        if kind == "ridge":
            readout = RidgeReadout(
                coef=arrays[f"{prefix}ridge_coef"],
                intercept=float(arrays[f"{prefix}ridge_intercept"][0]),
                alpha=float(arrays[f"{prefix}ridge_alpha"][0]),
            )
        elif kind == "mean":
            readout = MeanReadout(intercept=float(arrays[f"{prefix}mean_intercept"][0]))
        else:
            raise TrainLocalError(
                f"{directory}: unknown readout type {kind!r} for element {element}."
            )
        models[element] = ElementModel(
            element=element,
            features=FeatureScaler(
                mean=arrays[f"{prefix}feature_mean"],
                scale=arrays[f"{prefix}feature_scale"],
                constant=arrays[f"{prefix}feature_constant"],
            ),
            target=TargetScaler(
                mean=float(arrays[f"{prefix}target_mean"][0]),
                scale=float(arrays[f"{prefix}target_scale"][0]),
                degenerate=bool(arrays[f"{prefix}target_degenerate"][0]),
            ),
            readout=readout,
            hyperparameters=dict(meta.get("readout", {}).get("per_element", {}).get(element, {})),
        )

    dim = int(meta["descriptors"]["dim"])
    for element, model in models.items():
        if model.features.mean.shape[0] != dim:
            raise TrainLocalError(
                f"{directory}: element {element} has {model.features.mean.shape[0]} "
                f"feature means but the bundle declares D={dim}."
            )
    return Bundle(meta=meta, models=models, directory=directory)


def bundle_checkpoint(bundle: Bundle):
    """Locate the bundle's foundation checkpoint and prove it is the right bytes.

    A path is not an identity.  A checkpoint file can be replaced, and a
    floating name resolves through a cache to whatever is there today, so the
    recorded digest is re-computed before the checkpoint is used again.  Nothing
    is silently substituted.
    """
    from pathlib import Path

    from pysod.structures import sha256_file

    record = bundle.meta["checkpoint"]
    embedded = Path(bundle.directory) / BUNDLE_CHECKPOINT if bundle.directory else None
    if embedded is not None and embedded.is_file():
        path, where = embedded, "embedded in the bundle"
    else:
        path = Path(record["path"])
        where = "referenced by the bundle"
        if not path.is_file():
            raise TrainLocalError(
                f"the foundation checkpoint this model was fitted with is missing:\n"
                f"       {path}\n"
                f"       Recorded as {record['source']!r}, sha256 "
                f"{record['sha256'][:12]}….\n"
                "       Restore it, or refit with -embedcheckpoint to make the "
                "bundle self-contained."
            )
    digest = sha256_file(path)
    if digest != record["sha256"]:
        raise TrainLocalError(
            f"the foundation checkpoint {where} is not the one this model was "
            f"fitted with:\n"
            f"       {path}\n"
            f"       expected sha256 {record['sha256'][:16]}…, found "
            f"{digest[:16]}….\n"
            "       Predictions from a different checkpoint would be meaningless: "
            "the readout was\n"
            "       fitted in that checkpoint's feature coordinates."
        )
    return path, digest
