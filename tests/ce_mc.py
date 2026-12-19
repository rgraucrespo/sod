"""Run compiled CE MC through its wrapper and compare with exact pair energies."""
from math import exp, isclose
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

root = Path(sys.argv[1]).resolve()
bin_dir = Path(sys.argv[2]) if len(sys.argv) > 2 else root / "bin"
model = """SOD_CE_MODEL 1
Ni Mg absolute
1 3
1 0 0
0 1 0
0 0 1
0 0 0
0.01 0.002
orbit_1_0_0_0_1_-1_0_0 2 1 -0.005
1 0 0 0 1 -1 0 0
orbit_1_0_0_0_1_0_-1_0 2 1 -0.005
1 0 0 0 1 0 -1 0
orbit_1_0_0_0_1_0_0_-1 2 1 -0.005
1 0 0 0 1 0 0 -1
"""


def exact_energy(temperature):
    """All 351 two-substitution states fall into 81 neighbour and 270 distant pairs."""
    base = 27 * 0.01 + 23 * 0.002
    neighbor = base - 0.005 * (81 - 2 * 10)
    distant = base - 0.005 * (81 - 2 * 12)
    beta = 1 / (8.617333262e-5 * temperature) if temperature else 0
    wn = 81 * exp(-beta * (neighbor - distant))
    return (wn * neighbor + 270 * distant) / (wn + 270)


def read_summary(path):
    lines = path.read_text().splitlines()
    assert lines.pop(0) == "SOD_CE_OUTMC 2"
    assert lines.pop() == "end_ce_outmc"
    return dict(line.split(maxsplit=1) for line in lines)


with TemporaryDirectory() as tmp:
    project = Path(tmp)
    (project / "INSOD").write_text("CE MC test\n1 1 1 90 90 90\n1\nNi\n1\n0 0 0\n3 3 3\n1\n2\nMg Ni\n-1\n")
    shutil.copyfile(root / "sgo/001.sgo", project / "SGO")
    (project / "ce.model").write_text("root model is shadowed by the level model\n")
    level = project / "n02"
    level.mkdir()
    (level / "ce.model").write_text(model)
    (project / "TEMPERATURES").write_text("# intentionally out of order\n300\n900")
    (project / "INMC").write_text("0\n5000\nrandom\n1\n300\n0\n4242\n# mode\nhamiltonian CE\n")
    options = dict(cwd=project, env=dict(os.environ, TERM="dumb", SOD_PYTHON="/missing"),
                   text=True, capture_output=True)

    first = subprocess.run([bin_dir / "sod_mc.sh"], check=True, **options)
    assert first.stdout.index("MCT_900K") < first.stdout.index("MCT_300K")
    assert not (project / "EQMATRIX").exists()
    for temp in (300, 900):
        dest = level / f"MCT_{temp}K/CE"
        record = read_summary(dest / "OUTMC")
        assert record["model"] == "n02/ce.model"
        assert int(record["trials"]) == 5000 * 27
        assert 0 < float(record["acceptance"]) < 1
        assert isclose(float(record["mean_energy_eV"]), exact_energy(temp), abs_tol=0.0006)
        assert isclose(float(record["random_energy_eV"]), exact_energy(0), abs_tol=1e-13)
        assert float(record["max_energy_drift_eV"]) < 1e-12
        correlations = [line.split() for line in (dest / "OUTMC").read_text().splitlines()
                        if line.startswith("correlation ")]
        assert len(correlations) == 3 and record["observable_samples"] == "500"
        assert all(isclose(float(row[7]), ((23*23-27)/(27*26)), abs_tol=1e-14)
                   for row in correlations)
        # Reconstruct the pair energy and compare it with the same sampled
        # sweeps in the trace. The full production mean is tested above.
        trace = (dest / "MCTRACE").read_text().splitlines()
        stride = int(record["observable_stride"])
        assert stride == 10
        measurements = [float(energy) for phase, sweep, energy, _ in map(str.split, trace[1:])
                        if phase == "prod" and int(sweep) % stride == 0]
        assert len(trace) == 5301 and len(measurements) == int(record["observable_samples"])
        mean_pair = sum(float(row[5]) for row in correlations) / 3
        assert isclose(27*0.01 + 23*0.002 - 81*0.005*mean_pair,
                       sum(measurements)/len(measurements), rel_tol=0, abs_tol=1e-12)

    # Repeat the same seed regardless of the input order of the ladder.
    summary = level / "MCT_300K/CE/OUTMC"
    reference = summary.read_bytes()
    (project / "TEMPERATURES").write_text("900\n300\n")
    subprocess.run([bin_dir / "sod_mc.sh"], check=True, **options)
    assert summary.read_bytes() == reference

    # Selecting a named model works in a larger cell at the same composition.
    named = project / "other model"
    named.write_text(model)
    (project / "INMC").write_text("0\n100\nrandom\n0\n10\n0\n4242\nhamiltonian CE\nmc_cell 6 3 3\nobserve_cutoffs 1.42\n")
    subprocess.run([bin_dir / "sod_mc.sh", "-model", named.name], check=True, **options)
    record = read_summary(summary)
    assert record["model"] == named.name and record["repeats"] == "6 3 3"
    assert int(record["substitutions"]) == 4 and int(record["active_sites"]) == 54
    assert isclose(float(record["x"]), 2/27)
    assert any(line.startswith("correlation ") and line.endswith(" 0")
               for line in summary.read_text().splitlines())

    (project / "TEMPERATURES").write_text("300.2\n300.8\n")
    collision = subprocess.run([bin_dir / "sod_mc.sh"], **options)
    assert collision.returncode != 0 and "integer-K" in collision.stderr
    assert read_summary(summary) == record

    # Pure levels have a well-defined energy and variance but no legal swaps.
    input_file = project / "INSOD"
    input_file.write_text(input_file.read_text().replace("\n2\nMg Ni", "\n0\nMg Ni"))
    inmc = project / "INMC"
    inmc.write_text(inmc.read_text().replace("\n100\n", "\n3\n"))
    (project / "TEMPERATURES").write_text("500\n")
    subprocess.run([bin_dir / "sod_mc.sh", "-model", named.name], check=True, **options)
    pure = read_summary(project / "n00/MCT_500K/CE/OUTMC")
    assert pure["trials"] == "0" and pure["substitutions"] == "0"
    assert float(pure["variance_eV2"]) == 0
    assert isclose(float(pure["mean_energy_eV"]), 54 * (0.01 + 0.002 - 3 * 0.005))
    assert pure["observable_samples"] == "1"
    assert pure["warren_cowley"].endswith(" NA NA")

# Two accepted swaps per sweep would leave every snapshot identical.
with TemporaryDirectory() as tmp:
    project = Path(tmp)
    (project / "INSOD").write_text("Two sites\n1 1 1 90 90 90\n1\nNi\n1\n0 0 0\n2 1 1\n1\n1\nMg Ni\n-1\n")
    shutil.copyfile(root / "sgo/001.sgo", project / "SGO")
    (project / "ce.model").write_text("SOD_CE_MODEL 1\nNi Mg absolute\n1 0\n1 0 0\n0 1 0\n0 0 1\n0 0 0\n0 0\n")
    (project / "INMC").write_text("0\n1000\nrandom\n0\n10\n0\n42\nhamiltonian CE\nsnapshots 1\n")
    (project / "TEMPERATURES").write_text("300\n")
    subprocess.run([bin_dir / "sod_mc.sh"], check=True, **{**options, "cwd": project})
    snapshots = (project / "n01/MCT_300K/CE/SNAPSHOTS").read_text().splitlines()[3:]
    assert 400 < sum(row.split()[2] == "1" for row in snapshots) < 600
