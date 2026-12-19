"""Compare temperature-dependent CE sampling with fixed ECIs and enumeration."""
from itertools import combinations, product
from math import isclose
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

root = Path(sys.argv[1]).resolve()
bin_dir = Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else root / "bin"
in_plane = "orbit_1_0_0_0_1_-1_0_0"
out_of_plane = "orbit_1_0_0_0_1_0_0_-1"
model = f"""SOD_CE_MODEL 1
Ni Mg absolute
1 2
1 0 0
0 1 0
0 0 1
0 0 0
0.01 0.002
{in_plane} 2 2 -0.005
1 0 0 0 1 -1 0 0
1 0 0 0 1 0 -1 0
{out_of_plane} 2 1 -0.011
1 0 0 0 1 0 0 -1
"""
cells = list(product(range(3), repeat=3))
links = [[(i, cells.index(cell[:axis]+((cell[axis]-1) % 3,)+cell[axis+1:]))
          for i, cell in enumerate(cells)] for axis in range(3)]


def exact_energy(sites, planar, axial):
    occupied = set(sites)
    correlations = [sum(1-2*((a in occupied) != (b in occupied)) for a, b in axis)
                    for axis in links]
    return 27*0.01 + 23*0.002 + planar*sum(correlations[:2]) + axial*correlations[2]


def summary(directory):
    lines = (directory / "OUTMC").read_text().splitlines()
    assert lines[0] == "SOD_CE_OUTMC 2" and lines[-1] == "end_ce_outmc"
    return dict(line.split(maxsplit=1) for line in lines[1:-1])


def trace(directory):
    return (directory / "MCTRACE").read_text().splitlines()


def effective_ecis(directory):
    rows = (directory / "OUTMC").read_text().splitlines()
    return {row.split()[1]: float(row.split()[2]) for row in rows
            if row.startswith("effective_eci_eV_per_instance ")}


with TemporaryDirectory() as scratch:
    project = Path(scratch)
    level = project / "n02"
    level.mkdir()
    (project / "INSOD").write_text("CE slope test\n1 1 1 90 90 90\n1\nNi\n1\n0 0 0\n3 3 3\n1\n2\nMg Ni\n-1\n")
    shutil.copyfile(root / "sgo/075.sgo", project / "SGO")
    temperatures = project / "TEMPERATURES"
    temperatures.write_text("300\n900\n")
    (project / "INMC").write_text("0\n140\n1 2\n1\n12\n0\n4242\nhamiltonian CE\nsnapshots 1\n")
    (level / "ce.model").write_text(model)
    (project / "ce.model.dT").write_text("invalid project sidecar shadowed by the level model\n")
    level_sidecar = level / "ce.model.dT"
    hot = level / "MCT_900K/CE"
    cold = level / "MCT_300K/CE"
    options = dict(cwd=project, env=dict(os.environ, TERM="dumb", SOD_PYTHON="/missing"),
                   text=True, capture_output=True)
    mc = [bin_dir / "sod_mc.sh"]
    mcstat = [bin_dir / "sod_mcstat.sh"]

    def run(command, expected_error=None, cwd=project):
        result = subprocess.run(command, **{**options, "cwd": cwd})
        if expected_error:
            assert result.returncode != 0 and expected_error in result.stderr, result.stderr
        else:
            assert result.returncode == 0, result.stdout+result.stderr
        return result

    run(mc)
    baseline = [(trace(dest), summary(dest)) for dest in (hot, cold)]
    for contents in ("", f"# header\n\t\n{in_plane}\t0 # signed zero follows\n{out_of_plane} -0"):
        level_sidecar.write_text(contents)
        run(mc)
        for dest, (old_trace, old_summary) in zip((hot, cold), baseline):
            assert trace(dest) == old_trace
            record = summary(dest)
            assert all(record[key] == value for key, value in old_summary.items())
            assert record["eci_slope_file"] == "n02/ce.model.dT"
            assert len(record["eci_slope_crc64"]) == 16
    run(mcstat, cwd=level)

    named = project / "fitted model"
    named.write_text(model)
    sidecar = project / "fitted model.dT"
    sidecar.write_text(f"{in_plane} 4e-5\n{out_of_plane} -3e-5\n")
    command = [*mc, "-model", named.name]
    run(command)

    def check_temperature(dest, temp):
        planar, axial = -0.005+temp*4e-5, -0.011-temp*3e-5
        energies = [exact_energy(pair, planar, axial) for pair in combinations(range(27), 2)]
        record = summary(dest)
        assert record["ce_hamiltonian"] == "temperature_dependent"
        assert record["eci_slope_file"] == sidecar.name
        assert float(record["effective_constant_eV_per_parent_cell"]) == 0.01
        assert float(record["effective_point_eci_eV_per_site"]) == 0.002
        assert "heat_capacity_eV_per_K" not in record
        ecis = effective_ecis(dest)
        assert ecis.keys() == {in_plane, out_of_plane}
        # The compiler may contract the multiply and add in the ECI update.
        assert isclose(ecis[in_plane], planar, rel_tol=0.0, abs_tol=1e-15)
        assert isclose(ecis[out_of_plane], axial, rel_tol=0.0, abs_tol=1e-15)
        assert isclose(float(record["effective_random_energy_eV"]), sum(energies)/len(energies), abs_tol=1e-13)
        assert float(record["max_energy_drift_eV"]) < 1e-12

        steps = [(line.split()[0], float(line.split()[2])) for line in trace(dest)[1:]]
        # Equilibration precedes the first resync within sample_temperature.
        for phase, energy in steps:
            if phase == "equil":
                assert min(abs(energy-exact) for exact in energies) < 1e-12
        snapshots = (dest / "SNAPSHOTS").read_text().splitlines()[3:]
        production = [energy for phase, energy in steps if phase == "prod"]
        assert len(snapshots) == len(production) == 140
        for snapshot, energy in zip(snapshots, production):
            sites = [int(site)-1 for site in snapshot.split()[2:]]
            assert isclose(energy, exact_energy(sites, planar, axial), abs_tol=1e-12)
        return ecis[in_plane], ecis[out_of_plane]

    check_temperature(cold, 300)
    planar, axial = check_temperature(hot, 900)
    run(mcstat, "temperature integration requires fixed ECIs", cwd=level)
    temperatures.write_text("900\n")
    dependent_trace, dependent_summary = trace(hot), summary(hot)

    # The hottest point starts at the explicit sites with the same RNG seed.
    # Replay the exact ECIs from OUTMC so both calculations use identical inputs.
    fixed = project / "fixed.model"
    fixed.write_text(model.replace("-0.005", repr(planar)).replace("-0.011", repr(axial)))
    run([*mc, "-model", fixed.name])
    assert trace(hot)[1:] == dependent_trace[1:]
    fixed_summary = summary(hot)
    for key in ("mean_energy_eV", "random_energy_eV", "variance_eV2", "block_sem_eV"):
        assert fixed_summary[key] == dependent_summary["effective_"+key]
    assert fixed_summary["heat_capacity_eV_per_K"] == dependent_summary["effective_fluctuation_eV_per_K"]

    sidecar.write_text(f"{in_plane} 4e-5\n")
    run(command)
    sparse = summary(hot)
    assert sparse["eci_slope_crc64"] != dependent_summary["eci_slope_crc64"]
    assert effective_ecis(hot)[out_of_plane] == -0.011

    saved = (hot / "OUTMC").read_bytes()
    for bad, error in (
        (f"{in_plane} 0\n{in_plane} 1", "duplicate orbit"),
        ("point 0.1", "unknown fitted orbit"),
        (f"{in_plane} NaN", "slope must be finite"),
        (f"{in_plane} /", "expected orbit_id and slope"),
        (f"{in_plane} oops", "invalid slope"),
        (f"{in_plane} 0 extra", "expected orbit_id and slope"),
        (f"{in_plane} 1e308", "nonfinite effective ECI"),
    ):
        sidecar.write_text(bad+"\n")
        error_output = run(command, error).stderr
        assert sidecar.name in error_output
        assert (hot / "OUTMC").read_bytes() == saved
