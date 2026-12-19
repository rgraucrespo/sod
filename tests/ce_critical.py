"""Check CE finite-size heat capacity against a small partition function."""
from math import exp, isclose
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

root = Path(sys.argv[1]).resolve()
bin_dir = Path(sys.argv[2]).resolve()
kb = 8.617333262e-5
temps = (40, 60, 80, 120, 165, 240)
model = """SOD_CE_MODEL 1
Ni Mg absolute
1 3
1 0 0
0 1 0
0 0 1
0 0 0
0.125 0.25
orbit_1_0_0_0_1_1_0_0 2 1 -0.005
1 0 0 0 1 1 0 0
orbit_1_0_0_0_1_0_1_0 2 1 -0.005
1 0 0 0 1 0 1 0
orbit_1_0_0_0_1_0_0_1 2 1 -0.005
1 0 0 0 1 0 0 1
"""


def exact_capacity(temp):
    # For two substitutions on the 27 sites there are 81 neighboring
    # pairs and 270 distant pairs. Their energies differ by 0.02 eV.
    gap = 0.02
    p = 81/(81+270*exp(-gap/(kb*temp)))
    return p*(1-p)*gap**2/(kb*temp**2)/27


with TemporaryDirectory() as scratch:
    project = Path(scratch)
    level = project / "n02"
    (project / "INSOD").write_text("CE peak test\n1 1 1 90 90 90\n1\nNi\n1\n0 0 0\n3 3 3\n1\n2\nMg Ni\n-1\n")
    shutil.copyfile(root / "sgo/001.sgo", project / "SGO")
    (project / "ce.model").write_text(model)
    ladder = project / "TEMPERATURES"
    ladder.write_text("\n".join(map(str, temps))+"\n")
    inmc = project / "INMC"
    controls = "0\n40000\nrandom\n0\n1000\n0\n4291\nhamiltonian CE\nn_meas 200\n"
    inmc.write_text(controls+"critical_scan\n")
    cells = project / "CE_CELLS"
    size_list = "# two exact compositions\n3 3 3\n3 3 6\n"
    cells.write_text(size_list)
    options = dict(env=dict(os.environ, TERM="dumb", SOD_PYTHON="/missing", SOD_MC_JOBS="1"),
                   text=True, capture_output=True)
    mc = [bin_dir / "sod_mc.sh"]
    stat = [bin_dir / "sod_mcstat.sh", "-critical"]
    output = level / "critical_ce.dat"
    repeats = ("3x3x3", "3x3x6")

    def run(command, cwd, error=None, jobs="1"):
        result = subprocess.run(command, cwd=cwd, **{**options, "env": dict(options["env"], SOD_MC_JOBS=jobs)})
        if error is None:
            assert result.returncode == 0, result.stdout+result.stderr
        else:
            assert result.returncode != 0 and error in result.stderr, result.stdout+result.stderr

    def rows():
        return [line.split() for line in output.read_text().splitlines() if not line.startswith("#")]

    def outmc(temp, label):
        return level / f"MCT_{temp}K/CE_cells/{label}/OUTMC"

    def edit(path, **fields):
        path.write_text("\n".join(f"{line.split()[0]} {fields[line.split()[0]]}"
                                  if line.split()[0] in fields else line
                                  for line in path.read_text().splitlines())+"\n")

    for bad, message in (
        ("3 3 3\n4 4 4\n", "cannot represent the exact INSOD composition"),
        ("3 3 3\n3 3 3\n", "duplicate repeat triple"),
        ("3 3 3\n3 3 6 /\n", "three positive repeats"),
    ):
        cells.write_text(bad)
        run(mc, project, message)
        assert not level.exists()
    cells.write_text(size_list)
    run(mc, project, "SOD_MC_JOBS must be a positive integer", jobs="0")
    cells.write_text("3 3 3\n4 4 4\n")
    run(mc, project, "cannot represent the exact INSOD composition", jobs="2")
    assert not level.exists()
    cells.write_text(size_list)
    inmc.write_text(controls+"critical_scan\nmc_cell 3 3 3\n")
    run(mc, project, "critical_scan uses CE_CELLS")
    inmc.write_text(controls+"critical_scan\n")
    ladder.write_text("60\n80\n")
    run(mc, project, "critical_scan needs at least three temperatures")
    ladder.write_text("\n".join(map(str, temps))+"\n")
    sidecar = project / "ce.model.dT"
    sidecar.write_text("orbit_1_0_0_0_1_1_0_0 0.00001\n")
    run(mc, project, "critical_scan requires fixed ECIs")
    run(mc, project, "critical_scan requires fixed ECIs", jobs="2")
    assert not level.exists()
    sidecar.write_text("orbit_1_0_0_0_1_1_0_0 0\n")
    run(mc, project)
    run([bin_dir / "sod_mcstat.sh"], level, "Use sod_mcstat.sh -critical")
    run(stat, level)
    serial = {outmc(t, label): outmc(t, label).read_bytes() for t in temps for label in repeats}
    serial_report = output.read_bytes()
    run(mc, project, jobs="2")
    run(stat, level)
    assert all(path.read_bytes() == content for path, content in serial.items())
    assert output.read_bytes() == serial_report
    named = project / "named CE model"
    named.write_text(model)
    run([*mc, "-model", named.name], project, jobs="2")
    assert f"model {named.name}\n" in outmc(temps[0], repeats[0]).read_text()
    measured = []
    for t in temps:
        summary = dict(line.split(maxsplit=1) for line in outmc(t, repeats[0]).read_text().splitlines()[1:-1])
        value = float(summary["heat_capacity_eV_per_K"])/27
        assert isclose(value, exact_capacity(t), rel_tol=0.15 if t == temps[0] else 0.10), (t, value, exact_capacity(t))
        measured.append(value)
    small, large = rows()
    assert small[:4] == ["3", "3", "3", "27"] and large[:4] == ["3", "3", "6", "54"]
    assert float(small[4]) == max(measured) and float(small[5]) == max(temps, key=exact_capacity)
    assert small[-1] == "bracketed"

    # An asymmetric grid still locates the vertex of a quadratic exactly.
    for t in temps:
        edit(outmc(t, repeats[0]), heat_capacity_eV_per_K=27*(100000-(t-91)**2))
        edit(outmc(t, repeats[1]), heat_capacity_eV_per_K=54*t)
    run(stat, level)
    small, large = rows()
    assert list(map(float, small[4:9])) == [99879, 80, 60, 120, 91]
    assert large[-1] == "edge" and large[6:9] == ["NA"]*3
    for t in temps:
        edit(outmc(t, repeats[1]), heat_capacity_eV_per_K=54)
    run(stat, level)
    assert rows()[1][5:] == ["NA", "NA", "NA", "NA", "tied"]

    complete = output.read_bytes()
    point = outmc(240, repeats[1])
    original = point.read_text()
    for fields, message in (
        (dict(model_crc64="0000000000000000"), "model fingerprint differs"),
        (dict(x=f"{5/54:.17g}", substitutions=5), "composition differs across sizes"),
        (dict(repeats="3 3 3"), "repeats differ from CE_CELLS"),
        (dict(heat_capacity_eV_per_K="NaN"), "invalid CE heat capacity"),
        (dict(ce_hamiltonian="temperature_dependent"), "critical scan requires fixed ECIs"),
    ):
        edit(point, **fields)
        run(stat, level, message)
        assert output.read_bytes() == complete
        point.write_text(original)
    point.unlink()
    run(stat, level, "missing CE summary")
    assert output.read_bytes() == complete
