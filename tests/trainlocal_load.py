"""Reload a bundle in a fresh process; refuse a swapped checkpoint."""
import json
import pathlib
import sys

import numpy as np

sys.path.insert(0, sys.argv[1])
import pysod.mace.readout as M  # noqa: E402

tmp = pathlib.Path(sys.argv[2])
bundle = M.load_bundle(tmp / "model")
X = np.load(tmp / "X.npy")
worst = float(np.abs(bundle.models["Sn"].predict(X) - np.load(tmp / "expected.npy")).max())
assert worst == 0.0, f"the reloaded model does not reproduce its predictions ({worst})"

M.bundle_checkpoint(bundle)                    # verifies the recorded digest

# A path is not an identity: predictions from different checkpoint bytes would
# be meaningless, because the readout was fitted in that checkpoint's feature
# coordinates.
(tmp / "fake.model").write_bytes(b"a completely different checkpoint")
try:
    M.bundle_checkpoint(bundle)
except M.TrainLocalError as exc:
    assert "sha256" in str(exc), str(exc)
else:
    raise SystemExit("a swapped foundation checkpoint was not detected")

meta = json.loads((tmp / "model" / "bundle.json").read_text())
meta["descriptors"]["dim"] = 11
(tmp / "model" / "bundle.json").write_text(json.dumps(meta))
try:
    M.load_bundle(tmp / "model")
except M.TrainLocalError:
    pass
else:
    raise SystemExit("an incompatible descriptor width was accepted")

print("ok")
