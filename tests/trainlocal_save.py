"""Save a bundle, and check its identifier tracks the fitted numbers.

Paired with trainlocal_load.py, which reads it back in a genuinely fresh
process -- the point being that nothing of the fit survives but the files.
"""
import hashlib
import pathlib
import sys

import numpy as np

sys.path.insert(0, sys.argv[1])
import pysod.mace.readout as M  # noqa: E402

tmp = pathlib.Path(sys.argv[2])
rng = np.random.default_rng(3)
X = rng.normal(size=(40, 12))
y = X @ rng.normal(size=12) + 300
model = M.fit_element("Sn", X, y, alpha=0.5)
np.save(tmp / "X.npy", X)
np.save(tmp / "expected.npy", model.predict(X))

checkpoint = tmp / "fake.model"
checkpoint.write_bytes(b"pretend this is a foundation model")
meta = {
    "property": {"name": "p", "units": "ppm", "reference": ""},
    "checkpoint": {
        "source": "medium-0b2", "path": str(checkpoint),
        "sha256": hashlib.sha256(checkpoint.read_bytes()).hexdigest(),
        "size": checkpoint.stat().st_size, "embedded": False,
    },
    "descriptors": {
        "invariants_only": True, "num_layers": "all", "dim": 12,
        "dtype": "float64", "device": "cpu",
    },
    "elements": {"supported": [50]},
    "structure": {"filename": "s.cif", "format": "cif", "atom_index_base": 1},
}
written = M.save_bundle(tmp / "model", meta, {"Sn": model})

# The identifier comes from the fitted numbers, so an identical refit repeats it
# and any change to a coefficient changes it.  It is stamped into every
# ATOMDATA_PRED, so it has to mean something.
again = M.fit_element("Sn", X, y, alpha=0.5)
assert M.model_identifier("p", {"Sn": again}) == written["model_id"]
moved = M.fit_element("Sn", X, y, alpha=0.6)
assert M.model_identifier("p", {"Sn": moved}) != written["model_id"]

print("ok")
