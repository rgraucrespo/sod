"""Native binary CE discovery and independent solver checks."""
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

root = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(root))
from pysod.cefit import CEFitError, scan


def check_scan():
    with TemporaryDirectory() as scratch:
        project = Path(scratch)
        example = root / "examples/example15"
        for name in ["INSOD", "SGO"]:
            shutil.copyfile(example / name, project / name)
        for name in ["n00", "n02"]:
            (project / name).mkdir()
            shutil.copyfile(example / name / "ENSEMBLE", project / name / "ENSEMBLE")
        (project / "n00/ENERGIES").write_text("1 1.0\n")
        energies = project / "n02/ENERGIES"
        energies.write_text("# sparse and reordered\n4 4D0\n2 -2.0 # eV\n")
        (project / "n02/ERRORS").write_text("4 0.25\n")
        selection = project / "CONFSELECT"
        selection.write_text("# selection\nn02/c004\nn02/c02\nn02/c3\nn00/c001\n")
        result = scan(project, configs=selection)
        assert [(o.level, o.index, o.energy, o.sigma) for o in result.observations] == [
            ("n00", 1, 1, None), ("n02", 2, -2, None), ("n02", 4, 4, 0.25)]
        assert result.observations[0].positions == ()
        assert result.missing_requested == ("n02/c3",)
        try:
            result.require_observations()
        except CEFitError as exc:
            assert "n02/c3" in str(exc)
        else:
            raise AssertionError("missing requested label accepted")
        report = subprocess.check_output(
            [root / "bin/sod_cefit.sh", "scan", "-configs", selection],
            cwd=project / "n02", text=True, env=dict(os.environ, SOD_PYTHON=sys.executable))
        assert "2 selected configuration(s)" in report and "n02/c3" in report
        energies.write_text("4 4\n4 3\n")
        try:
            scan(project)
        except CEFitError as exc:
            assert "duplicate configuration ID 4" in str(exc)
        else:
            raise AssertionError("duplicate energy ID accepted")


def check_batch():
    from pysod.cefit import evaluate_features
    import numpy as np
    from pysod.cefit.solver import fit

    with TemporaryDirectory() as scratch:
        project = Path(scratch)
        fixture = root / "examples/example15"
        for name in ("INSOD", "SGO"):
            shutil.copyfile(fixture / name, project / name)
        for name in ("n00", "n01", "n02", "n24"):
            (project / name).mkdir()
            for filename in ("ENSEMBLE", "ENERGIES"):
                shutil.copyfile(fixture / name / filename, project / name / filename)
        ince = project / "INCE"
        ince.write_text("# maximum order and cutoff in Å\n2\n3.3\n")
        selection = project / "CONFSELECT"
        selection.write_text("n02/c011\nn02/c001\nn02/c002\nn00/c01\nn01/c1\nn24/c1\n")
        data = scan(project, configs=selection)
        batch = evaluate_features(project, data, ince)
        assert [orbit.multiplicity for orbit in batch.orbits] == [1, 3, 6]
        assert batch.rows[0] == (8, 24, 48)
        assert tuple(len(row.positions) for row in data.observations) == (0, 1, 2, 2, 2, 24)
        assert [row[1] for row in batch.rows] == [24, 22, 20, 20, 20, -24]
        assert batch.rows[-1] == (8, -24, 48)
        matrix, names = batch.design_matrix(data.n_cells)
        tied, tied_names = batch.design_matrix(data.n_cells, ties={"combined": names[1:]})
        assert tied_names == ("constant", "combined")
        np.testing.assert_allclose(tied[:, 1], matrix[:, 1] + matrix[:, 2])
        known = [4.0, 0.1, -0.3]
        result = fit(matrix, matrix @ known, names)
        np.testing.assert_allclose(result.coefficients, known)


def check_solver():
    import numpy as np
    from pysod.cefit.solver import RankDeficientError, fit

    # Compare to a simultaneous weighted fit with explicit nuisance columns.
    x = np.array([[0, 1], [2, 0], [3, 3], [1, 0], [2, 2], [4, 1]])
    groups = np.array(["n01"] * 3 + ["n02"] * 3)
    dummy = np.column_stack([groups == "n01", groups == "n02"])
    y = x @ [0.45, -0.2] + dummy @ [12, -15]
    sigma = np.array([1, 2, 0.5, 3, 1, 2])
    result = fit(x, y, ["pair", "triplet"], groups=groups, sigma=sigma)
    np.testing.assert_allclose(result.coefficients, [0.45, -0.2])
    np.testing.assert_allclose(list(result.offsets.values()), [12, -15])
    assert result.residual_dof == 2

    y = y + [0.1, 0, -0.2, 0, 0.3, 0]
    result = fit(x, y, ["pair", "triplet"], groups=groups, sigma=sigma)
    design = np.column_stack([x, dummy]) / sigma[:, None]
    expected = np.linalg.lstsq(design, y / sigma, rcond=None)[0]
    np.testing.assert_allclose(result.coefficients, expected[:2])
    np.testing.assert_allclose(result.covariance, np.linalg.inv(design.T @ design)[:2, :2])

    for matrix, kwargs in [
        ([[1, 1], [2, 2]], {}),
        ([[1, 0]], {}),
        ([[0.1], [0.1], [0.1]], {"groups": ["n01"] * 3}),
        ([[1, 1], [2, 2 + 1e-10]], {"rcond": 1e-8}),
    ]:
        names = ["pair", "triplet"][:len(matrix[0])]
        try:
            fit(matrix, [0] * len(matrix), names, **kwargs)
        except RankDeficientError as exc:
            assert exc.null_vectors.shape == (len(names) - exc.rank, len(names))
            assert "unresolved combinations" in str(exc)
        else:
            raise AssertionError("rank-deficient model accepted")


def check_workflow():
    import csv
    import json
    from dataclasses import replace

    import numpy as np

    from pysod import insod
    from pysod.cefit import evaluate_features, evaluate_model, train
    from pysod.paths import SodLayoutError
    from pysod.run import SodRunError

    with TemporaryDirectory() as scratch:
        project = Path(scratch)
        fixture = root / "examples/example15"
        for name in ("INSOD", "SGO"):
            shutil.copyfile(fixture / name, project / name)
        for level in ("n00", "n01", "n02", "n03", "n21", "n22", "n23", "n24"):
            (project / level).mkdir()
            for filename in ("ENSEMBLE", "ENERGIES"):
                shutil.copyfile(fixture / level / filename, project / level / filename)
        ince = project / "INCE"
        ince.write_text("2\n3.3\n")
        data = scan(project)
        batch = evaluate_features(project, data, ince)
        known = [4.0, 0.1, -0.3]
        expected = np.asarray(batch.rows) @ known
        for item in data.coverage:
            rows = [f"{obs.index} {energy:.17g}" for obs, energy in zip(data.observations, expected)
                    if obs.level == item.level]
            (project / item.level / "ENERGIES").write_text("\n".join(reversed(rows))+"\n")

        wrapper = root / "bin/sod_cefit.sh"
        kwargs = dict(cwd=project, text=True, env=dict(os.environ, SOD_PYTHON=sys.executable))
        subprocess.check_output([wrapper, "crossval", "-folds", "3"], **kwargs)
        cv = project / "cefit/crossval"
        with (cv / "predictions.tsv").open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        assert len(rows) == len(data.observations)
        assert {row["fold"] for row in rows} == {"1", "2", "3"}
        np.testing.assert_allclose([float(row["predicted_eV_per_parent_cell"]) for row in rows],
                                   expected/data.n_cells, atol=1e-12)
        assert "Reused" in subprocess.check_output([wrapper, "crossval", "-folds", "3"], **kwargs)

        # A singleton keeps its fold when its energy changes. Its held-out
        # prediction must stay fixed because its label never enters that fit.
        original_cv = (project / "n00/ENERGIES").read_text()
        (project / "n00/ENERGIES").write_text(f"1 {expected[0]+1:.17g}\n")
        subprocess.check_output([wrapper, "crossval", "-folds", "3", "-force"], **kwargs)
        with (cv / "predictions.tsv").open() as handle:
            changed = next(csv.DictReader(handle, delimiter="\t"))
        assert changed["fold"] == rows[0]["fold"]
        assert changed["predicted_eV_per_parent_cell"] == rows[0]["predicted_eV_per_parent_cell"]
        assert changed["observed_eV_per_parent_cell"] != rows[0]["observed_eV_per_parent_cell"]
        (project / "n00/ENERGIES").write_text(original_cv)

        # Reserve a configuration for the independent export check.
        held = next(i for i, row in enumerate(data.observations) if row.level == "n02")
        selection = project / "CONFSELECT"
        selection.write_text("".join(f"{row.level}/c{row.index}\n"
                                     for i, row in enumerate(data.observations) if i != held))
        subprocess.check_output([wrapper, "train", "-configs", selection], **kwargs)
        manifest = json.loads((project / "cefit/train/manifest.json").read_text())
        np.testing.assert_allclose(list(manifest["coefficients"].values()), known)
        model = project / "ce.model"
        original = model.read_bytes()
        observation = data.observations[held]
        np.testing.assert_allclose(evaluate_model(project, model, [observation]), [expected[held]])

        (project / "TEMPERATURES").write_text("600\n")
        (project / "INMC").write_text("0\n32\nrandom\n0\n10\n0\n42\nhamiltonian CE\nmc_cell 4 2 2\n")
        subprocess.check_output([root / "bin/sod_mc.sh"], **{
            **kwargs, "env": {**kwargs["env"], "TERM": "dumb", "SOD_PYTHON": "/missing"}})
        sampled = (project / "n12/MCT_600K/CE/OUTMC").read_text()
        assert "repeats 4 2 2" in sampled and "substitutions 24" in sampled
        assert not (project / "EQMATRIX").exists()

        # ENSEMBLE indices are basis-major, with z running fastest. Add each
        # original substitution at its corresponding site in the second copy.
        doubled = project / "double"
        doubled.mkdir()
        parent = insod.read(project / "INSOD")
        na, nb, nc = parent.supercell
        parent.supercell = (2*na, nb, nc)
        insod.write(doubled / "INSOD", parent)
        shutil.copyfile(project / "SGO", doubled / "SGO")
        positions = []
        for global_site in observation.positions:
            basis, cell = divmod(global_site-data.first_site, data.n_cells)
            first = 1 + 2*(data.first_site-1) + basis*2*data.n_cells + cell
            positions.extend([first, first+data.n_cells])
        np.testing.assert_allclose(
            evaluate_model(doubled, model, [replace(observation, positions=tuple(positions))]),
            [2*expected[held]])

        corrupt = project / "bad.model"
        corrupt.write_text(original.decode().replace("SOD_CE_MODEL 1", "SOD_CE_MODEL 99", 1))
        try:
            evaluate_model(project, corrupt, [observation])
        except SodRunError as exc:
            assert "Invalid CE model version" in exc.result.stderr
        else:
            raise AssertionError("unsupported model version accepted")

        from pysod.cefit.workflow import _folds
        assert not np.array_equal(_folds(data.observations, 3, 1), _folds(data.observations, 3, 2))
        kwargs_level = {**kwargs, "cwd": project / "n02"}
        (project / "n02/ERRORS").write_text("".join(
            f"{row.index} 0.5\n" for row in data.observations if row.level == "n02"))
        subprocess.check_output([wrapper, "train", "-offsets", "per-level",
                                 "-weights", "uncertainty"], **kwargs_level)
        local = json.loads((project / "n02/cefit/train/manifest.json").read_text())
        np.testing.assert_allclose(list(local["coefficients"].values()), [known[2]])
        np.testing.assert_allclose(list(local["offsets"].values()), [(8*known[0]+20*known[1])/8])
        np.testing.assert_allclose(
            evaluate_model(project, project / "n02/ce.model", [observation]),
            [batch.rows[held][2]*known[2]])

        assert train(project, configs=selection).reused
        selection.write_text("n00/c1\n")
        try:
            train(project, configs=selection)
        except SodLayoutError as exc:
            assert "different run" in str(exc)
        else:
            raise AssertionError("changed inputs replaced an existing fit")
        try:
            train(project, configs=selection, force=True)
        except CEFitError as exc:
            assert "unresolved combinations" in str(exc)
        else:
            raise AssertionError("rank-deficient refit accepted")
        assert model.read_bytes() == original


if sys.argv[2] == "scan":
    check_scan()
elif sys.argv[2] == "batch":
    check_batch()
elif sys.argv[2] == "workflow":
    check_workflow()
else:
    check_solver()
