"""Scoring a model: single points at the DFT geometries, and optional relaxation.

**Single-point scoring is the primary metric.**  SOD DFT relaxations typically
use a loose force tolerance (``EDIFFG = -0.05`` or similar), so their endpoints
are converged only to that.  Comparing an MLIP's own minimum against such an
endpoint mixes two convergence levels and drags the MLIP's optimizer settings
into the measurement.  Evaluating the model *at* the DFT geometries compares
like with like, with no optimizer in the loop.  It is a different question from
"which configuration would this model relax to the lowest energy": on the LTPO
set the pretrained model scores ``c049`` lowest at the DFT geometries and
``c079`` -- the DFT answer -- after relaxing.  The second is the better test of
a *potential* and the worse test of a *fit*, because it is dominated by how the
optimizer was configured.

:func:`relax` answers the different question of relaxing and ranking *new*
configurations that have no DFT reference; ``sod_mace_run.sh -relax
-checkpoint`` is the user-facing way to do that on a whole level.

Energy alignment is composition-aware.  An MLIP's absolute energy zero is
arbitrary relative to a DFT reference.  Within one ``nXX`` the composition is
fixed and the mismatch is a single unobservable constant; across levels it is
one constant *per element*, so the shifts are fitted by least squares -- which
reduces exactly to the single-constant case when composition is fixed.  Ranking
is reported *per level*, because ranking across compositions is not meaningful
without formation energies.

scipy is not a dependency of pysod, so the rank correlation is computed here
from numpy directly.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

# The alignment and rank-correlation helpers below are plain numpy, so nvalchemi
# and torch are imported inside the functions that forward a model.  That keeps
# `align` and `spearman` importable -- and testable -- on the smaller stack.

# eV/A^3 -> GPa
GPA = 160.21766208


# ── energy alignment ──────────────────────────────────────────────────────────


def composition_matrix(counts: list[dict[int, int]],
                       species: list[int] | None = None):
    """The ``(n_structures, n_species)`` matrix of atom counts."""
    if species is None:
        species = sorted({z for entry in counts for z in entry})
    matrix = np.zeros((len(counts), len(species)))
    for row, entry in enumerate(counts):
        for column, z in enumerate(species):
            matrix[row, column] = entry.get(z, 0)
    return matrix, species


def align(pred: np.ndarray, true: np.ndarray, counts: list[dict[int, int]]):
    """Align ``pred`` onto ``true`` by a per-element shift, and say what was fitted.

    Fitting consumes degrees of freedom (one per element present, fewer when the
    composition is fixed and the design matrix is rank-deficient), so the count
    is reported: on a small evaluation set it flatters the metrics slightly.
    """
    matrix, species = composition_matrix(counts)
    delta, *_ = np.linalg.lstsq(matrix, true - pred, rcond=None)
    aligned = pred + matrix @ delta
    return aligned, {
        "species": [int(z) for z in species],
        "shift_per_atom_eV": {int(z): float(d) for z, d in zip(species, delta)},
        "dof_used": int(np.linalg.matrix_rank(matrix)),
        "n_structures": int(len(pred)),
    }


def rank_average(values: np.ndarray) -> np.ndarray:
    """Ranks with ties averaged -- the ranking scipy's spearmanr uses."""
    order = np.argsort(values, kind="mergesort")
    ranks = np.empty(len(values), dtype=float)
    ranks[order] = np.arange(len(values), dtype=float)
    sorted_values = values[order]
    start = 0
    for position in range(1, len(values) + 1):
        if position == len(values) or sorted_values[position] != sorted_values[start]:
            if position - start > 1:
                ranks[order[start:position]] = ranks[order[start:position]].mean()
            start = position
    return ranks


def spearman(a: np.ndarray, b: np.ndarray) -> float:
    """Spearman rank correlation, without pulling scipy into the stack."""
    if len(a) < 2:
        return float("nan")
    ra, rb = rank_average(np.asarray(a, float)), rank_average(np.asarray(b, float))
    ra = ra - ra.mean()
    rb = rb - rb.mean()
    denominator = float(np.sqrt((ra ** 2).sum() * (rb ** 2).sum()))
    return float((ra * rb).sum() / denominator) if denominator > 0 else float("nan")


# ── single-point scoring ──────────────────────────────────────────────────────


def predict_store(model, store: Path, batch_size: int = 8,
                  cutoff: float | None = None, device: str = "cuda") -> dict:
    """Forward every frame in a Zarr store; forces and stress need grad enabled."""
    import torch

    from nvalchemi.data.datapipes import AtomicDataZarrReader, DataLoader, Dataset
    from nvalchemi.hooks import NeighborListHook
    from nvalchemi.models.base import NeighborConfig

    cutoff = cutoff or float(model.model.r_max)
    neighbor_hook = NeighborListHook(NeighborConfig(cutoff=cutoff))
    dataset = Dataset(AtomicDataZarrReader(str(store)), device=device)
    loader = DataLoader(dataset, batch_size=batch_size, shuffle=False, prefetch_factor=0)

    keys = ("e_pred", "e_true", "f_pred", "f_true", "s_pred", "s_true")
    out: dict[str, list] = {key: [] for key in keys}
    for batch in loader:
        neighbor_hook._rebuild(batch)
        prediction = model(batch)
        out["e_pred"].append(prediction["energy"].detach().flatten().cpu())
        out["e_true"].append(batch.energy.detach().flatten().cpu())
        out["f_pred"].append(prediction["forces"].detach().cpu())
        out["f_true"].append(batch.forces.detach().cpu())
        if prediction.get("stress") is not None and getattr(batch, "stress", None) is not None:
            out["s_pred"].append(prediction["stress"].detach().cpu())
            out["s_true"].append(batch.stress.detach().cpu())
    dataset.close()
    return {key: (torch.cat(value).double().numpy() if value else None)
            for key, value in out.items()}


def score(model, data_dir: Path, split: str = "test", batch_size: int = 8,
          device: str = "cuda") -> dict:
    """Single-point metrics on one split, with composition-aware alignment."""
    data_dir = Path(data_dir)
    info = json.loads((data_dir / "split.json").read_text())
    raw = predict_store(model, data_dir / f"{split}.zarr", batch_size, device=device)
    index = info["frame_index"][split]
    meta = info["meta"]
    if len(index) != len(raw["e_pred"]):
        raise RuntimeError(
            f"{data_dir}/split.json does not match the order of {split}.zarr "
            f"({len(index)} indexed frames, {len(raw['e_pred'])} in the store)")

    counts = [{int(z): n for z, n in meta[key]["composition"].items()}
              for key, _, _ in index]
    e_pred, alignment = align(raw["e_pred"], raw["e_true"], counts)
    residual = e_pred - raw["e_true"]
    natoms = np.array([meta[key]["n_atoms"] for key, _, _ in index], dtype=float)

    result = {
        "split": split,
        "n_frames": len(index),
        "n_configs": len({key for key, _, _ in index}),
        "alignment": alignment,
        "energy_rmse_meV_cell": float(np.sqrt((residual ** 2).mean()) * 1000),
        "energy_rmse_meV_atom": float(np.sqrt(((residual / natoms) ** 2).mean()) * 1000),
        "energy_mae_meV_cell": float(np.abs(residual).mean() * 1000),
        "force_rmse_eV_A": float(np.sqrt(((raw["f_pred"] - raw["f_true"]) ** 2).mean())),
        "force_target_rms_eV_A": float(np.sqrt((raw["f_true"] ** 2).mean())),
    }
    if raw["s_pred"] is not None:
        stress_error = (raw["s_pred"] - raw["s_true"]).ravel() * GPA
        result["stress_rmse_GPa"] = float(np.sqrt((stress_error ** 2).mean()))

    # Ranking is only meaningful within a level: across nXX the composition, and
    # therefore the absolute energy, differs.  Only genuine relaxed endpoints
    # count -- an unfinished relaxation never sets is_final.
    finals = [i for i, (_, _, is_final) in enumerate(index) if is_final]
    per_level: dict[str, dict] = {}
    for level in sorted({meta[index[i][0]]["level"] for i in finals}):
        chosen = [i for i in finals if meta[index[i][0]]["level"] == level]
        if len(chosen) < 3:
            continue
        predicted = e_pred[chosen] - e_pred[chosen].mean()
        actual = raw["e_true"][chosen] - raw["e_true"][chosen].mean()
        keys = [index[i][0] for i in chosen]
        per_level[level] = {
            "n": len(chosen),
            "rel_energy_rmse_meV": float(np.sqrt(((predicted - actual) ** 2).mean()) * 1000),
            "spearman": spearman(predicted, actual),
            "spread_meV": float((actual.max() - actual.min()) * 1000),
            "ground_state_pred": keys[int(predicted.argmin())],
            "ground_state_dft": keys[int(actual.argmin())],
        }
    result["ranking"] = per_level
    return result


def report(result: dict, label: str = "", say=print) -> None:
    say("")
    say(f"=== {label or result['split']} -- {result['n_frames']} frames, "
        f"{result['n_configs']} configurations ===")
    say(f"  energy RMSE   {result['energy_rmse_meV_cell']:8.1f} meV/cell"
        f"   ({result['energy_rmse_meV_atom']:.2f} meV/atom)")
    say(f"  force  RMSE   {result['force_rmse_eV_A']:8.4f} eV/A"
        f"   (target RMS {result['force_target_rms_eV_A']:.4f})")
    if "stress_rmse_GPa" in result:
        say(f"  stress RMSE   {result['stress_rmse_GPa']:8.4f} GPa")
    alignment = result["alignment"]
    say(f"  energy alignment fitted {alignment['dof_used']} d.o.f. over "
        f"{len(alignment['species'])} species on {alignment['n_structures']} frames")
    for level, entry in result["ranking"].items():
        matched = entry["ground_state_pred"] == entry["ground_state_dft"]
        say(f"  [{level}] ranking over {entry['n']} configurations: "
            f"RMSE {entry['rel_energy_rmse_meV']:.1f} meV, "
            f"Spearman {entry['spearman']:.4f}, "
            f"spread {entry['spread_meV']:.0f} meV, "
            f"ground state {'MATCH' if matched else 'MISMATCH'}")


def merge_folds(results: list[dict]) -> dict:
    """Pool per-fold held-out results into one honest number.

    Every configuration is scored by the fold that never trained on it, so the
    frame counts add and the RMSEs combine in quadrature, weighted by count.

    Rank correlation is **averaged over the folds, not recomputed over their
    union.**  Each fold's model has its own energy zero, so its predictions are
    comparable only with the DFT energies of its own held-out configurations;
    concatenating separately centred subsets and taking one rank correlation
    over the whole thing mixes several zeros and reports a better number than
    the data supports.  On the LTPO set that difference is 0.9171 pooled against
    0.9063 averaged, for the same predictions.  Ranking *RMSE* is unaffected --
    it is computed on differences -- so it does pool in quadrature.
    """
    frames = np.array([r["n_frames"] for r in results], dtype=float)
    weight = frames / frames.sum()

    def pooled(key: str) -> float:
        return float(np.sqrt(np.sum(weight * np.array([r[key] ** 2 for r in results]))))

    merged = {
        "n_folds": len(results),
        "n_frames": int(frames.sum()),
        "n_configs": int(sum(r["n_configs"] for r in results)),
        "energy_rmse_meV_cell": pooled("energy_rmse_meV_cell"),
        "energy_rmse_meV_atom": pooled("energy_rmse_meV_atom"),
        "force_rmse_eV_A": pooled("force_rmse_eV_A"),
        "force_target_rms_eV_A": pooled("force_target_rms_eV_A"),
    }
    if all("stress_rmse_GPa" in r for r in results):
        merged["stress_rmse_GPa"] = pooled("stress_rmse_GPa")
    ranking = [entry for r in results for entry in r["ranking"].values()]
    if ranking:
        counts = np.array([entry["n"] for entry in ranking], dtype=float)
        merged["ranking_rmse_meV"] = float(np.sqrt(np.sum(
            counts / counts.sum()
            * np.array([entry["rel_energy_rmse_meV"] ** 2 for entry in ranking]))))
        merged["spearman_mean"] = float(np.mean(
            [entry["spearman"] for entry in ranking]))
        merged["ground_state_matches"] = int(sum(
            entry["ground_state_pred"] == entry["ground_state_dft"] for entry in ranking))
        merged["ground_state_tests"] = len(ranking)
    return merged


# ── relaxation ────────────────────────────────────────────────────────────────


def relax(model, atoms_list, fmax: float = 0.01, dt: float = 0.01,
          n_steps: int = 4000, device: str = "cuda") -> dict:
    """Batched variable-cell relaxation of many structures at once.

    ``fmax`` is a real accuracy knob: a loose threshold stops measurably short
    of the minimum.  ``ConvergenceHook.from_fmax`` tests atomic forces only --
    the cell is relaxed but is not part of the stopping test.
    """
    import torch

    from nvalchemi.data import AtomicData, Batch
    from nvalchemi.dynamics import ConvergenceHook, DynamicsStage, FIRE2VariableCell
    from nvalchemi.hooks import NeighborListHook
    from nvalchemi.models.base import NeighborConfig

    cutoff = float(model.model.r_max)
    batch = Batch.from_data_list(
        [AtomicData.from_atoms(atoms, dtype=torch.float32, device=device)
         for atoms in atoms_list])
    # every key the integrator declares in __needs_keys__ must exist up front
    batch.forces = torch.zeros_like(batch.positions)
    batch.energy = torch.zeros((batch.num_graphs, 1), device=device)
    batch.stress = torch.zeros((batch.num_graphs, 3, 3), device=device)

    hook = NeighborListHook(NeighborConfig(cutoff=cutoff),
                            stage=DynamicsStage.BEFORE_COMPUTE)
    dynamics = FIRE2VariableCell(model=model, dt=dt, n_steps=n_steps, hooks=[hook],
                                 convergence_hook=ConvergenceHook.from_fmax(fmax))
    out = dynamics.run(batch)
    norms = torch.linalg.norm(out.forces.detach(), dim=-1)
    per_graph = torch.zeros(out.num_graphs, device=norms.device, dtype=norms.dtype)
    per_graph = per_graph.scatter_reduce(0, out.batch_idx, norms, reduce="amax")
    return {
        "energy": out.energy.detach().cpu().numpy().ravel(),
        "volume": torch.linalg.det(out.cell.detach()).abs().cpu().numpy(),
        "fmax": per_graph.cpu().numpy(),
    }
