"""Check fixed-Hamiltonian CE integration against a small partition function."""
from math import exp, isclose, log, sqrt
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

root = Path(sys.argv[1]).resolve()
bin_dir = Path(sys.argv[2]) if len(sys.argv) > 2 else root / "bin"
kb = 8.617333262e-5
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


def exact(temperature, *, mean=False):
    # 81 adjacent pairs of substitutions, 270 more distant pairs.
    # The constants cancel in ΔF, but are present in the MC energies.
    base = 27*0.125 + 23*0.25
    adjacent = base-0.005*(81-2*10)
    distant = base-0.005*(81-2*12)
    random = (81*adjacent+270*distant)/351
    inverse = 1/(kb*temperature)
    w_adjacent = 81*exp(-inverse*(adjacent-random))
    w_distant = 270*exp(-inverse*(distant-random))
    if mean:
        return (w_adjacent*adjacent+w_distant*distant)/(w_adjacent+w_distant)
    return -log((w_adjacent+w_distant)/351)/inverse/27


def table(path):
    return [line.split() for line in path.read_text().splitlines() if not line.startswith("#")]


with TemporaryDirectory() as scratch:
    project = Path(scratch)
    (project / "INSOD").write_text("CE TI test\n1 1 1 90 90 90\n1\nNi\n1\n0 0 0\n3 3 3\n1\n2\nMg Ni\n-1\n")
    shutil.copyfile(root / "sgo/001.sgo", project / "SGO")
    model_path = project / "ce.model"
    model_path.write_text(model)
    inmc = "0\n12000\nrandom\n0\n500\n0\n4291\nhamiltonian CE\n"
    (project / "INMC").write_text(inmc)
    ladder = project / "TEMPERATURES"
    temperature_rows = [4800/k for k in range(1,17)]
    full_ladder = "# cooler first\n"+"\n".join(f"{t:.17g}" for t in reversed(temperature_rows))
    ladder.write_text(full_ladder)
    options = dict(cwd=project, env=dict(os.environ, TERM="dumb", SOD_PYTHON="/missing"),
                   text=True, capture_output=True)
    subprocess.run([bin_dir / "sod_mc.sh"], check=True, **options)
    level = project / "n02"
    stat = [bin_dir / "sod_mcstat.sh"]
    opts_stat = {**options, "cwd": level}
    output = level / "thermodynamics_ce.dat"
    subprocess.run(stat, check=True, **opts_stat)
    rows = table(output)
    assert len(rows) == 16
    for row in rows:
        t, _, _, de, df, ds, se, sf, ss, trapezoid, shift = map(float,row)
        assert abs(df-exact(t)) < 4*sf + 2.e-8, (t, df, exact(t), sf)
        assert isclose(ds, (de-df)/t, abs_tol=1e-16)
        assert isclose(shift, df-trapezoid, abs_tol=1e-16)
        assert min(se,sf,ss) > 0

    # Feed the exact mean at each temperature through the same reader, to
    # verify the quadrature separately from the statistical MC error.
    saved = {}
    for temp in temperature_rows:
        p = level / f"MCT_{int(temp)}K/CE/OUTMC"
        saved[p] = p.read_text()
        p.write_text("\n".join(f"mean_energy_eV {exact(temp, mean=True):.17g}"
                               if line.startswith("mean_energy_eV ") else line
                               for line in saved[p].splitlines())+"\n")
    subprocess.run(stat, check=True, **opts_stat)
    for row in table(output):
        t, df = float(row[0]), float(row[4])
        assert abs(df-exact(t)) < 1.e-8
    for p, text in saved.items():
        p.write_text(text)

    mixed = level / "MCT_300K/CPMEh"
    mixed.mkdir()
    ambiguous = subprocess.run(stat, **opts_stat)
    assert ambiguous.returncode != 0 and "both CE and CPME" in ambiguous.stderr
    stat = [*stat, "-hamiltonian", "CE"]
    subprocess.run(stat, check=True, **opts_stat)

    original = output.read_bytes()
    requested = level / "MCT_320K/CE/OUTMC"
    backup = requested.read_text()
    # Reusing the same path for a different fitted model must be detected.
    model_path.write_text(model.replace("-0.005", "-0.006"))
    ladder.write_text("320\n")
    subprocess.run([bin_dir / "sod_mc.sh"], check=True, **options)
    ladder.write_text(full_ladder)
    model_path.write_text(model)
    refused = subprocess.run(stat, **opts_stat)
    assert refused.returncode != 0 and "fingerprint differs" in refused.stderr
    assert output.read_bytes() == original
    requested.write_text(backup)

    for key, replacement, message in (
        ("repeats", "repeats 9 1 3", "cell or composition differs"),
        ("x", "x 0.9", "x disagrees"),
        ("temperature_K", "temperature_K 321", "temperature differs"),
        ("energy_units", "energy_units eV_per_site", "expected total eV"),
        ("ce_hamiltonian", "ce_hamiltonian temperature_dependent", "requires fixed ECIs"),
        ("end_ce_outmc", "", "incomplete CE summary"),
    ):
        requested.write_text("\n".join(replacement if line.split()[0] == key else line
                                        for line in backup.splitlines())+"\n")
        refused = subprocess.run(stat, **opts_stat)
        assert refused.returncode != 0 and message in refused.stderr, refused.stderr
        assert output.read_bytes() == original
    requested.unlink()
    refused = subprocess.run(stat, **opts_stat)
    assert refused.returncode != 0 and "missing CE summary" in refused.stderr
    assert output.read_bytes() == original
    requested.write_text(backup)

    # The first two points plus the exact zero form one Simpson panel.
    ladder.write_text("4800\n2400\n")
    for temp in (4800,2400):
        path = level / f"MCT_{temp}K/CE/OUTMC"
        path.write_text("\n".join("block_sem_eV 0.027" if line.startswith("block_sem_eV ") else line
                                  for line in path.read_text().splitlines())+"\n")
    subprocess.run(stat, check=True, **opts_stat)
    cold = list(map(float,table(output)[0]))
    assert isclose(cold[7], 0.001*sqrt((2/3)**2+(1/6)**2), abs_tol=1e-14)
    assert isclose(cold[8], 0.001*sqrt((2/3)**2+(5/6)**2)/2400, abs_tol=1e-14)

    # With zero interactions, constant and point energies cancel exactly.
    model_path.write_text(model.replace("-0.005", "0"))
    (project / "INMC").write_text(inmc.replace("12000", "1"))
    subprocess.run([bin_dir / "sod_mc.sh"], check=True, **options)
    subprocess.run(stat, check=True, **opts_stat)
    for row in table(output):
        assert all(float(value) == 0 for value in row[3:6])
        assert row[6:9] == ["NA","NA","NA"]
