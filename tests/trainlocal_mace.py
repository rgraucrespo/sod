"""Real MACE: the symmetries a descriptor must obey, and the element check.

Deliberately not replaced by a mock when no checkpoint is available -- the
caller skips instead.  A synthetic stand-in would prove nothing about MACE while
letting the suite report coverage it does not have.
"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, sys.argv[1])
import pysod.structures as D  # noqa: E402
import pysod.mace.descriptors as X  # noqa: E402

root = pathlib.Path(sys.argv[1])
cif = root / "examples/example01/FILER0_mace/n04/c01/configuration.cif"

# MACECalculator's constructor calls torch.set_default_dtype(), which is
# process-wide.  These descriptors are float64 on purpose, so a leak would leave
# a later float32 consumer -- sod_mace_finetune, whose nvalchemi pipeline is
# float32 throughout -- building a model that emits float64 energies against
# float32 targets and failing inside a loss function, far from the cause.
import torch  # noqa: E402

before_dtype = torch.get_default_dtype()

extractor = X.load_extractor(X.resolve_checkpoint(checkpoint=sys.argv[2]), device="cpu")
assert torch.get_default_dtype() is before_dtype, (
    f"load_extractor left torch's default dtype at {torch.get_default_dtype()}, "
    f"not {before_dtype}")
atoms = D.read_structure(cif, "cif").atoms
base = extractor.descriptors(atoms, "n04/c01")
assert torch.get_default_dtype() is before_dtype, (
    f"descriptors() left torch's default dtype at {torch.get_default_dtype()}, "
    f"not {before_dtype}")
# The precision the extractor works in is its own business, and stays float64.
assert base.dtype == np.float64, f"descriptors came back as {base.dtype}"
assert base.shape == (len(atoms), extractor.dim)
assert np.isfinite(base).all()

# float64 descriptors reproduce to ~1e-14, so 1e-9 is loose by five orders of
# magnitude and still catches any real symmetry breakage.
tol = 1e-9

moved = atoms.copy()
moved.translate([1.234, -0.567, 2.0])
moved.wrap()
assert np.abs(extractor.descriptors(moved, "t") - base).max() < tol, "not translation invariant"

rotation = np.array([0.3, -0.7, 1.1])
angle = float(np.linalg.norm(rotation))
axis = rotation / angle
skew = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
R = np.eye(3) + np.sin(angle) * skew + (1 - np.cos(angle)) * (skew @ skew)
turned = atoms.copy()
turned.set_cell(np.asarray(atoms.get_cell()) @ R.T, scale_atoms=False)
turned.set_positions(atoms.get_positions() @ R.T)
assert np.abs(extractor.descriptors(turned, "r") - base).max() < tol, "not rotation invariant"

order = np.random.default_rng(0).permutation(len(atoms))
shuffled = extractor.descriptors(atoms[order], "p")
assert np.abs(shuffled - base[order]).max() < tol, "descriptors are not permutation covariant"

# Elements are checked whether or not they carry labels: an unlabelled
# neighbour still enters the message passing behind a labelled atom.
try:
    extractor.check_elements([50, 88], "n01/c01")     # Ra is outside mace-mp
except D.TrainLocalError as exc:
    assert "Ra" in str(exc), str(exc)
else:
    raise SystemExit("an unsupported element was accepted")

try:
    X.resolve_checkpoint("no-such-foundation-model")
except D.TrainLocalError:
    pass
else:
    raise SystemExit("an unknown foundation-model name was accepted")

print("ok")
