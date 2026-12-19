"""Export fine-tuned weights as a native MACE checkpoint, and verify the export.

``MACEWrapper.export_model`` pickles the bare MACE module, which
``mace.calculators.MACECalculator(model_paths=[...])`` loads directly -- and
which ``pysod.mace.backend.load_model`` also accepts, so the fine-tuned model
drops straight into ``sod_mace_run.sh -checkpoint`` with no nvalchemi in the
loop.  That is what closes the loop: fine-tune on the configurations you
calculated, then re-rank the whole ensemble with the improved potential.

An export that silently disagrees with the model it came from is worse than no
export, so the round-trip is checked before the file is considered usable.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import torch
from ase.calculators.calculator import Calculator, all_changes
from ase.stress import full_3x3_to_voigt_6_stress

from nvalchemi.data import AtomicData, Batch
from nvalchemi.hooks import NeighborListHook
from nvalchemi.models.base import NeighborConfig

E_TOL_meV = 1.0
F_TOL = 1e-3


class NVAlchemiCalculator(Calculator):
    """ASE calculator over a wrapped nvalchemi model, for single-point checks."""

    implemented_properties = ["energy", "free_energy", "forces", "stress"]

    def __init__(self, model, cutoff: float | None = None, device: str = "cuda"):
        super().__init__()
        self.model = model
        self.device = device
        self._neighbors = NeighborListHook(
            NeighborConfig(cutoff=cutoff or float(model.model.r_max)))

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        batch = Batch.from_data_list(
            [AtomicData.from_atoms(atoms, dtype=torch.float32, device=self.device)])
        self._neighbors._rebuild(batch)
        out = self.model(batch)
        energy = float(out["energy"].detach())
        self.results["energy"] = energy
        self.results["free_energy"] = energy
        self.results["forces"] = out["forces"].detach().cpu().numpy()
        if out.get("stress") is not None:
            self.results["stress"] = full_3x3_to_voigt_6_stress(
                out["stress"].detach().cpu().numpy()[0])


def export_native(model, path: Path, say=print) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    model.export_model(path)
    say(f"  exported native MACE model -> {path} "
        f"({path.stat().st_size / 1e6:.1f} MB)")
    return path


def verify_export(model, native: Path, structures, device: str = "cuda",
                  say=print) -> dict:
    """Compare the exported file against the wrapper it came from.

    Refuses rather than warns: a model that does not reproduce its own source
    would give wrong energies for every later run, silently.
    """
    from mace.calculators import MACECalculator

    ours = NVAlchemiCalculator(model, device=device)
    theirs = MACECalculator(model_paths=[str(native)], device=device,
                            default_dtype="float32")
    worst_energy = worst_force = 0.0
    say(f"  verifying the export on {len(structures)} structure(s):")
    for atoms in structures:
        a, b = atoms.copy(), atoms.copy()
        a.calc, b.calc = ours, theirs
        delta_e = abs(a.get_potential_energy() - b.get_potential_energy())
        delta_f = float(np.abs(a.get_forces() - b.get_forces()).max())
        worst_energy = max(worst_energy, delta_e)
        worst_force = max(worst_force, delta_f)
        say(f"    dE {delta_e * 1000:.4f} meV   max dF {delta_f:.6f} eV/A")
    if worst_energy * 1000 > E_TOL_meV or worst_force > F_TOL:
        raise SystemExit(
            f"Error: {native} does not reproduce the model it came from "
            f"(max dE {worst_energy * 1000:.3f} meV, max dF {worst_force:.2e} eV/A).\n"
            "       Refusing to leave an export that would give wrong energies.")
    say(f"  -> verified (max dE {worst_energy * 1000:.4f} meV, "
        f"max dF {worst_force:.2e} eV/A)")
    return {"max_dE_meV": worst_energy * 1000, "max_dF_eV_A": worst_force}
