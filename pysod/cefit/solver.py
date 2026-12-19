"""Weighted least squares for precomputed CE features, in eV per parent cell."""

from dataclasses import dataclass

import numpy as np

from .data import CEFitError


class RankDeficientError(CEFitError):
    """The selected configurations cannot distinguish all fitted interactions."""

    def __init__(self, rank, names, null_vectors):
        self.rank = rank
        self.null_vectors = null_vectors
        terms = []
        for vector in null_vectors[:3]:
            dominant = np.argsort(-np.abs(vector))[:4]
            terms.append(" ".join(f"{vector[j]:+.3g} {names[j]}" for j in dominant if vector[j]))
        super().__init__(f"fit rank {rank}/{len(names)}; unresolved combinations: "
                         + "; ".join(terms))


@dataclass(frozen=True)
class Fit:
    coefficients: np.ndarray
    covariance: np.ndarray | None
    offsets: dict[str, float]
    singular_values: np.ndarray
    threshold: float
    condition: float
    residual_dof: int


def fit(features, energies, names, *, sigma=None, groups=None, rcond=None) -> Fit:
    """Fit per-parent-cell features and labels with optional known uncertainties.

    If groups are supplied, eliminate a nuisance offset per group by weighted
    centring. The caller supplies only interaction columns in this mode.
    """
    matrix = np.asarray(features, dtype=np.float64)
    response = np.asarray(energies, dtype=np.float64)
    names = tuple(names)
    if (matrix.ndim != 2 or not all(matrix.shape) or
            response.shape != (matrix.shape[0],) or len(names) != matrix.shape[1] or
            len(set(names)) != len(names)):
        raise CEFitError("expected a nonempty feature matrix, one label per row and unique column names")
    if not np.isfinite(matrix).all() or not np.isfinite(response).all():
        raise CEFitError("features and energies must be finite")
    if rcond is not None and (not np.isfinite(rcond) or not 0 < rcond < 1):
        raise CEFitError("rcond must be between zero and one")
    row_scale = np.ones(len(response))
    if sigma is not None:
        sigma = np.asarray(sigma, dtype=np.float64)
        if sigma.shape != response.shape or not np.isfinite(sigma).all() or np.any(sigma <= 0):
            raise CEFitError("expected one finite positive uncertainty per observation")
        with np.errstate(over="ignore"):
            row_scale = 1 / sigma
    with np.errstate(over="ignore", under="ignore"):
        weights = row_scale**2
    if not np.isfinite(weights.sum()) or np.any(weights == 0):
        raise CEFitError("uncertainty weights exceed the supported floating-point range")

    centred_matrix, centred_response = matrix.copy(), response.copy()
    means = {}
    if groups is not None:
        groups = np.asarray(groups)
        if groups.shape != response.shape or groups.dtype.kind not in "US":
            raise CEFitError("expected one text group label per observation")
        for group in np.unique(groups):
            rows = groups == group
            xmean = np.average(matrix[rows], axis=0, weights=weights[rows])
            ymean = np.average(response[rows], weights=weights[rows])
            centred_matrix[rows] -= xmean
            centred_response[rows] -= ymean
            means[str(group)] = (xmean, ymean)

    design = centred_matrix * row_scale[:, None]
    labels = centred_response * row_scale
    if not np.isfinite(design).all() or not np.isfinite(labels).all():
        raise CEFitError("weighted features or energies exceed the floating-point range")
    nrows, ncols = design.shape
    try:
        # Wide matrices need the extra right singular vectors for their null space.
        u, singular, vh = np.linalg.svd(design, full_matrices=nrows < ncols)
    except np.linalg.LinAlgError as exc:
        raise CEFitError("CE singular value decomposition did not converge") from exc
    relative_threshold = np.finfo(design.dtype).eps * max(design.shape) if rcond is None else rcond
    # Centring can leave roundoff even in a column constant within every group.
    # Measure that noise against the original weighted columns.
    scale = singular[0]
    if means:
        scale = max(scale, np.max(np.abs(matrix * row_scale[:, None])))
    threshold = relative_threshold * scale
    rank = int(np.count_nonzero(singular > threshold))
    if rank < ncols:
        raise RankDeficientError(rank, names, vh[rank:])

    coefficients = vh.T @ ((u.T @ labels) / singular)
    offsets = {group: float(ymean - xmean @ coefficients)
               for group, (xmean, ymean) in means.items()}
    dof = nrows - rank - len(means)
    cov = None
    if sigma is not None or dof > 0:
        inverse = vh.T / singular
        variance = 1.0
        if sigma is None:
            residual = design @ coefficients - labels
            variance = float(residual @ residual) / dof
        cov = (inverse @ inverse.T) * variance
    return Fit(coefficients, cov, offsets, singular, float(threshold),
               float(singular[0] / singular[-1]), dof)
