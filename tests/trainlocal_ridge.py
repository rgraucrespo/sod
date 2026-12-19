"""Ridge, against an independent implementation, including D > N.

scikit-learn is an optional dependency of the tests only -- the tool solves the
ridge itself -- so when it is present it serves as a genuinely independent
oracle, and when it is not the penalised normal equations do.
"""
import sys

import numpy as np

sys.path.insert(0, sys.argv[1])
import pysod.mace.readout as M  # noqa: E402

try:
    from sklearn.linear_model import Ridge
except ImportError:
    Ridge = None

rng = np.random.default_rng(7)
for n, dim in [(20, 50), (200, 30), (5, 256)]:      # the first and last are D > N
    X = rng.normal(size=(n, dim))
    y = rng.normal(size=n) * 10 + 300
    for alpha in (1e-4, 1.0, 1e4):
        ours = M.RidgeReadout.fit(X, y, alpha)
        if Ridge is not None:
            ref = Ridge(alpha=alpha, fit_intercept=True).fit(X, y)
            assert np.abs(ours.coef - ref.coef_).max() < 1e-9, (n, dim, alpha)
            assert abs(ours.intercept - ref.intercept_) < 1e-9, (n, dim, alpha)
        else:
            centre = X.mean(0)
            centred = X - centre
            weights = np.linalg.solve(
                centred.T @ centred + alpha * np.eye(dim), centred.T @ (y - y.mean())
            )
            assert np.abs(ours.coef - weights).max() < 1e-7, (n, dim, alpha)

# A constant column must not divide by zero, and must not change the width:
# a saved model describes a fixed feature space.
X = rng.normal(size=(10, 4))
X[:, 2] = 5.0
scaler = M.FeatureScaler.fit(X)
assert scaler.constant[2] and scaler.scale[2] == 1.0
transformed = scaler.transform(X)
assert np.isfinite(transformed).all() and transformed.shape == X.shape

# A constant target is a degenerate fit, reported as such, not a divide by zero.
target = M.TargetScaler.fit(np.full(6, 7.5))
assert target.degenerate and target.scale == 1.0
assert np.allclose(target.inverse(target.transform(np.full(6, 7.5))), 7.5)

print("ok")
