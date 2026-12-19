"""Resuming a training run: reused when it is the same work, refused when it is not.

A workflow with DFT in the middle is run, abandoned and resumed, so
``trainlocal.train`` does not raise when the work is already done -- it returns
the finished run.  That is only safe if "already done" means *this* run and not
merely *a* run, so the decision is made against the ``run_signature`` each run
records, and a run whose per-configuration predictions have since been deleted
is not complete however good its signature looks.

Everything here runs under a bare interpreter: deciding that a run is finished
reads JSON and stats files, and must not need numpy, torch or a GPU.  That is
part of what is being tested -- importing the module and taking the reuse path
with no MACE stack present has to work, because it is what a notebook cell does
when it is re-executed.
"""
import json
import pathlib
import sys
import tempfile

sys.path.insert(0, sys.argv[1])
import pysod.mace.trainlocal as T  # noqa: E402
from pysod.paths import SodLayoutError  # noqa: E402

if "numpy" in sys.modules or "torch" in sys.modules:
    raise SystemExit("importing pysod.mace.trainlocal pulled in the heavy stack")

CONFIGS = ("n00/c1", "n04/c1", "n04/c2")

# The arguments of the run being resumed. Spelled out rather than taken from
# train()'s defaults, so that adding an option to the signature has to be a
# deliberate change here too: an option that affects results and is left out of
# the signature would let a different run be reused as this one.
ARGUMENTS = dict(
    structure="configuration.cif", format="cif", labels="ATOMDATA",
    elements=["Ni"], property="test_shift", units="ppm", reference="",
    model="medium-0b2", checkpoint=None, readout="ridge", alpha=1.0,
    alpha_grid=None, group_by="configuration", outer_folds=5, inner_folds=3,
    seed=42, write_predictions=True, predictions="ATOMDATA_PRED",
    embed_checkpoint=False, skip_missing=False,
)

CALL = dict(
    structure="configuration.cif", structure_format="cif", labels="ATOMDATA",
    elements=["Ni"], property_name="test_shift", units="ppm", reference="",
    model="medium-0b2", checkpoint=None, readout="ridge", alpha=1.0,
    alpha_grid=None, group_by="configuration", outer_folds=5, inner_folds=3,
    seed=42, write_predictions=True, predictions_name="ATOMDATA_PRED",
    embed_checkpoint=False, skip_missing=False,
    say=lambda *_: None,
)


def project(directory: pathlib.Path) -> tuple[pathlib.Path, list[pathlib.Path]]:
    """A SODPROJECT skeleton: enough for train() to resolve its inputs."""
    root = directory / "SODPROJECT"
    (root / "n00" / "c1").mkdir(parents=True)
    (root / "n04" / "c1").mkdir(parents=True)
    (root / "n04" / "c2").mkdir(parents=True)
    # FILER = 0 (CIF) is what makes structure_filename() say configuration.cif.
    (root / "INSOD").write_text(
        "# a skeleton INSOD: only the FILER value is read here\n0\n"
    )
    for rel in CONFIGS:
        (root / rel / "configuration.cif").write_text("# not read on this path\n")
    return root, [root / "n00", root / "n04"]


def finished_run(root: pathlib.Path, out: pathlib.Path, levels, *,
                 signature=True, predictions=True) -> None:
    """Write what a completed run leaves behind: bundle, manifest, metrics, CSV."""
    (out / T.MODEL_DIR).mkdir(parents=True)
    (out / T.MODEL_DIR / "bundle.json").write_text(json.dumps({
        "format": "sod_mace_trainlocal/1",
        "model_id": "trainlocal-0123456789abcdef",
        "property": {"name": "test_shift", "units": "ppm", "reference": ""},
        "elements": {"trained": ["Ni"]},
        "data": {"n_labels": 24, "n_labelled_configurations": 2,
                 "n_selected_configurations": 3},
    }, indent=2) + "\n")
    (out / T.METRICS).write_text(json.dumps({
        "model_id": "trainlocal-0123456789abcdef",
        "property": {"name": "test_shift", "units": "ppm", "reference": ""},
        "grouping": "configuration",
        "elements": {"Ni": {"n_labels": 24, "held_out": {"mae": 0.25}}},
        "notes": {"Ni": ["a note the run made"]},
    }, indent=2) + "\n")
    manifest = {
        "root": str(root),
        "levels": [level.name for level in levels],
        "model_id": "trainlocal-0123456789abcdef",
        "structure": {"filename": "configuration.cif", "format": "cif"},
        "labels": {"filename": "ATOMDATA"},
        "elements": {"target": ["Ni"], "inferred": False,
                     "excluded_labels_by_element": {}},
        "predictions": {"filename": "ATOMDATA_PRED", "n_files": 3, "n_atoms": 6},
        "skipped_configurations": [],
        "configurations": [{"configuration": rel} for rel in CONFIGS],
    }
    if signature:
        manifest["run_signature"] = T.signature_of(root, levels, **ARGUMENTS)
    (out / T.MANIFEST).write_text(json.dumps(manifest, indent=2) + "\n")
    rows = ["configuration,level,atom_index,element,prediction,has_dft_label,"
            "dft_label,fitted_residual"]
    for rel in CONFIGS:
        for atom in (1, 2):
            rows.append(f"{rel},{rel.split('/')[0]},{atom},Ni,-6.4e+02,no,,")
    (out / T.PREDICTIONS_CSV).write_text("\n".join(rows) + "\n")
    if predictions:
        for rel in CONFIGS:
            (root / rel / "ATOMDATA_PRED").write_text(
                "# atom_index predicted_value\n1  -640.000000\n2  -639.000000\n"
            )


def refusal(root, levels, out, **overrides) -> str:
    """train() must refuse rather than silently do something else."""
    try:
        T.train(root, levels, out=out, **{**CALL, **overrides})
    except SodLayoutError as exc:
        return str(exc)
    raise SystemExit(f"train() did not refuse: {overrides}")


with tempfile.TemporaryDirectory() as directory:
    directory = pathlib.Path(directory)
    root, levels = project(directory)
    out = root / "runs" / "a"
    finished_run(root, out, levels)

    # 1. The same work: returned, not repeated. No stack is loaded to decide it.
    run = T.train(root, levels, out=out, **CALL)
    if not run.reused:
        raise SystemExit("an identical run was not reused")
    if "numpy" in sys.modules or "torch" in sys.modules:
        raise SystemExit("reusing a finished run loaded the heavy stack")
    if run.model_id != "trainlocal-0123456789abcdef":
        raise SystemExit(f"wrong model_id on reuse: {run.model_id}")
    if run.metrics["Ni"]["held_out"]["mae"] != 0.25:
        raise SystemExit("metrics were not read back from the finished run")
    if run.notes["Ni"] != ["a note the run made"]:
        raise SystemExit("notes were not read back from the finished run")
    if run.n_labels != 24 or run.n_selected_configurations != 3:
        raise SystemExit("counts were not read back from the finished run")
    if run.predictions is None or run.predictions.n_files != len(CONFIGS):
        raise SystemExit("the prediction table was not rebuilt on reuse")
    if run.predictions.n_atoms != 2 * len(CONFIGS):
        raise SystemExit("the rebuilt prediction table has the wrong atom count")
    if not run.predictions.reused:
        raise SystemExit("rebuilt predictions are not marked as reused")

    # 2. Different work in the same place: refused, and told what differs.
    #    Every entry of the signature is checked, because an option that moves
    #    results and is not compared is one that can be silently ignored.
    for option, value in (
        ("alpha", 0.1), ("seed", 7), ("group_by", "composition"),
        ("outer_folds", 4), ("inner_folds", 2), ("elements", ["Ni", "O"]),
        ("property_name", "other"), ("units", "kHz"), ("reference", "TMS"),
        ("labels", "ATOMDATA2"), ("model", "small-0b2"),
        ("checkpoint", "/tmp/some.model"), ("alpha_grid", [1.0, 10.0]),
        ("predictions_name", "OTHER_PRED"), ("skip_missing", True),
        ("embed_checkpoint", True), ("write_predictions", False),
    ):
        message = refusal(root, levels, out, **{option: value})
        if "already exists" not in message:
            raise SystemExit(f"[{option}] refusal does not say the run exists: {message}")
        if "-force" not in message:
            raise SystemExit(f"[{option}] refusal does not mention -force: {message}")

    # 3. A different level selection is different work too.
    message = refusal(root, [root / "n04"], out)
    if "already exists" not in message:
        raise SystemExit(f"a narrower level selection was not refused: {message}")

    # 4. Signature intact, predictions deleted: not complete, and not reused.
    (root / "n04" / "c2" / "ATOMDATA_PRED").unlink()
    message = refusal(root, levels, out)
    if "missing" not in message or "n04/c2" not in message:
        raise SystemExit(f"deleted predictions were not noticed: {message}")

    # 5. -nopredict runs have no predictions to check, so the same directory
    #    resumes for the matching call even with the file gone.
    nopredict = root / "runs" / "b"
    finished_run(root, nopredict, levels, predictions=False)
    manifest = json.loads((nopredict / T.MANIFEST).read_text())
    manifest["predictions"] = None
    manifest["run_signature"] = T.signature_of(
        root, levels, **{**ARGUMENTS, "write_predictions": False, "predictions": None}
    )
    (nopredict / T.MANIFEST).write_text(json.dumps(manifest, indent=2) + "\n")
    run = T.train(root, levels, out=nopredict, **{**CALL, "write_predictions": False})
    if not run.reused or run.predictions is not None:
        raise SystemExit("a -nopredict run did not resume as itself")

    # 6. A run from before signatures existed cannot be compared, so it is left
    #    alone rather than reused on a guess.
    old = root / "runs" / "old"
    finished_run(root, old, levels, signature=False)
    message = refusal(root, levels, old)
    if "earlier version" not in message:
        raise SystemExit(f"an unsignatured run was not refused clearly: {message}")

    # 7. A partial run -- interrupted before the bundle was saved -- is not a
    #    finished run, and falls back to the ordinary refusal to clobber.
    partial = root / "runs" / "partial"
    partial.mkdir(parents=True)
    (partial / T.MANIFEST).write_text("{}\n")
    message = refusal(root, levels, partial)
    if "not empty" not in message:
        raise SystemExit(f"a partial run was not refused as a non-empty -out: {message}")

print("ok")
