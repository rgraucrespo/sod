"""Validate the compiled CE coupling ladder against exact canonical sums."""
from itertools import combinations, product
from math import exp, hypot, isclose, log, sqrt
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

root = Path(sys.argv[1]).resolve()
bin_dir = Path(sys.argv[2]).resolve()
kb = 8.617333262e-5
temperature = 350
steps = 16
pair = "orbit_1_0_0_0_1_1_0_0"
triangle = "orbit_1_0_0_0_1_1_0_0_1_0_1_0"
model = f"""SOD_CE_MODEL 1
Ni Mg absolute
1 4
1 0 0
0 1 0
0 0 1
0 0 0
100.0 20.0
{pair} 2 1 -0.005
1 0 0 0 1 1 0 0
orbit_1_0_0_0_1_0_1_0 2 1 -0.005
1 0 0 0 1 0 1 0
orbit_1_0_0_0_1_0_0_1 2 1 -0.005
1 0 0 0 1 0 0 1
{triangle} 3 1 0.003
1 0 0 0 1 1 0 0 1 0 1 0
"""
cells = list(product(range(3), repeat=3))


def neighbor(cell, axis):
    return cells.index(cell[:axis]+((cell[axis]+1) % 3,)+cell[axis+1:])


neighbors = [tuple(neighbor(cell, axis) for axis in range(3)) for cell in cells]


def interaction(occupation, pair_slope=0, triangle_slope=0):
    spin = [-1 if i in occupation else 1 for i in range(27)]
    return sum(spin[i]*((-0.005+temperature*pair_slope)*spin[x]-0.005*(spin[y]+spin[z])
                       +(0.003+temperature*triangle_slope)*spin[x]*spin[y])
               for i, (x, y, z) in enumerate(neighbors))


def exact(pair_slope=0, triangle_slope=0):
    energies = [interaction(occ, pair_slope, triangle_slope) for occ in combinations(range(27), 2)]
    random = sum(energies)/len(energies)
    beta = 1/(kb*temperature)
    means = []
    for k in range(steps+1):
        weights = [exp(-beta*k/steps*(energy-random)) for energy in energies]
        means.append(sum(w*e for w, e in zip(weights, energies))/sum(weights))
    free_energy = -log(sum(weights)/len(energies))/beta/27
    return random, means, free_energy


def data_rows(path):
    return [line.split() for line in path.read_text().splitlines() if not line.startswith("#")]


with TemporaryDirectory() as scratch:
    project = Path(scratch)
    level = project / "n02"
    (project / "INSOD").write_text("CE coupling\n1 1 1 90 90 90\n1\nNi\n1\n0 0 0\n3 3 3\n1\n2\nMg Ni\n-1\n")
    shutil.copyfile(root / "sgo/001.sgo", project / "SGO")
    (project / "ce.model").write_text(model)
    temperatures = project / "TEMPERATURES"
    temperatures.write_text(f"{temperature}\n")
    inmc = project / "INMC"
    controls = "0\n14000\nrandom\n0\n500\n0\n4291\nhamiltonian CE\n"
    inmc.write_text(controls+f"lambda_ladder {steps}\n")
    options = dict(env=dict(os.environ, TERM="dumb", SOD_PYTHON="/missing"), text=True, capture_output=True)
    mc = [bin_dir / "sod_mc.sh"]
    stat = [bin_dir / "sod_mcstat.sh"]
    dest = level / f"MCT_{temperature}K/CE_lambda"
    summary = dest / "OUTMC"
    integrated = level / "thermodynamics_ce_lambda.dat"

    def run(command, cwd, error=None, jobs=1):
        result = subprocess.run(command, cwd=cwd, **{**options, "env": dict(options["env"], SOD_MC_JOBS=str(jobs))})
        if error is None:
            assert result.returncode == 0, result.stdout+result.stderr
        else:
            assert result.returncode != 0 and error in result.stderr, result.stdout+result.stderr

    def validate(pair_slope=0, triangle_slope=0):
        random, means, reference = exact(pair_slope, triangle_slope)
        header = {}
        points = []
        for fields in data_rows(summary):
            if fields[0] == "point":
                _, k, lam, energy, sem = fields
                assert int(k) == len(points) and float(lam) == int(k)/steps
                points.append((float(energy), float(sem)))
            elif len(fields) > 1:
                header[fields[0]] = fields[1]
        assert len(points) == steps+1
        assert isclose(float(header["random_interaction_eV"]), random, abs_tol=1e-13)
        assert points[0] == (float(header["random_interaction_eV"]), 0)
        for (value, sem), expected in zip(points, means):
            assert abs(value-expected) < 6*sem+1e-13, (value, expected, sem)
        point_out = dest / header["point_directory"] / f"LAMBDA_{steps}/OUTMC"
        per_point = dict(line.split(maxsplit=1) for line in point_out.read_text().splitlines()[:-1])
        assert float(per_point["mean_dE_dlambda_eV"]) == points[-1][0]
        assert "heat_capacity_eV_per_K" not in per_point
        t, k, v, v_rand, dv, free, sem_v, sem_f, trap, quadrature = map(float, data_rows(integrated)[0])
        assert (t, k) == (temperature, steps)
        assert isclose(v_rand, random/27, abs_tol=1e-15)
        assert isclose(v-v_rand, dv, abs_tol=1e-15)
        assert isclose(sem_v, points[-1][1]/27, abs_tol=1e-15)
        weights = [1, *[4 if j % 2 else 2 for j in range(1, steps)], 1]
        assert isclose(sem_f, sqrt(sum((w*point[1])**2 for w, point in zip(weights, points)))/(3*steps*27),
                       abs_tol=1e-15)
        assert abs(free-reference) < 5*sem_f+2*abs(quadrature)+1e-9
        assert isclose(quadrature, free-trap, abs_tol=1e-15)
        return free, sem_f, quadrature

    run(mc, project)
    run(stat, level)
    fixed_free, fixed_sem, fixed_quad = validate()
    assert "eci_slope_crc64 none" in summary.read_text()
    baseline = summary.read_text()
    completed = integrated.read_bytes()

    def parallel_output():
        lines = summary.read_text().splitlines()
        point_dir = next(line.split()[1] for line in lines if line.startswith("point_directory "))
        records = [(dest / point_dir / f"LAMBDA_{k}/OUTMC").read_bytes() for k in range(1,steps+1)]
        seeds = {line.split()[1] for record in records for line in record.splitlines()
                 if line.startswith(b"random_seed ")}
        assert len(seeds) == steps
        return [line for line in lines if not line.startswith("point_directory ")], records

    run(mc, project, jobs=4)
    run(stat, level)
    parallel_free, parallel_sem, parallel_quad = validate()
    assert abs(parallel_free-fixed_free) < 5*hypot(parallel_sem,fixed_sem)+2*(abs(parallel_quad)+abs(fixed_quad))
    parallel = parallel_output()
    run(mc, project, jobs=2)
    assert parallel_output() == parallel
    # A worker failure leaves the previous complete ladder available.
    previous = summary.read_bytes()
    inmc.write_text(controls.replace("random", "1 1")+f"lambda_ladder {steps}\n")
    run(mc, project, "Duplicate CE starting site", jobs=4)
    assert summary.read_bytes() == previous
    inmc.write_text(controls+f"lambda_ladder {steps}\n")
    summary.write_text(baseline)
    integrated.write_bytes(completed)
    point_lines = [line for line in baseline.splitlines() if line.startswith("point ")]
    bad_grid = point_lines[1].split()
    bad_grid[2] = "0.35"
    bad_origin = point_lines[0].split()
    bad_origin[3] = "0"
    for text, diagnostic in (
        (baseline.replace("end_ce_coupling\n", ""), "incomplete coupling summary"),
        (baseline.replace(point_lines[2], point_lines[1]), "missing, duplicate or out-of-order"),
        (baseline.replace(point_lines[1], " ".join(bad_grid)), "lambda disagrees"),
        (baseline.replace(point_lines[0], " ".join(bad_origin)), "invalid analytic lambda=0 endpoint"),
        (baseline.replace("temperature_K ", "temperature_K 3 # "), "invalid coupling record"),
        (baseline.replace("repeats 3 3 3", "repeats 27 2 2"), "too many parent cells"),
        (baseline+"point 0 0 0 0\n", "unexpected data after"),
    ):
        summary.write_text(text)
        run(stat, level, diagnostic)
        assert integrated.read_bytes() == completed
    temperatures.write_text(f"{temperature+0.25}\n")
    summary.write_text(baseline)
    run(stat, level, "target temperature differs")
    assert integrated.read_bytes() == completed
    temperatures.write_text(f"{temperature}\n")

    # Simpson's 3/8 panel integrates a cubic exactly, with a known SEM.
    random = float(next(line.split()[1] for line in baseline.splitlines()
                        if line.startswith("random_interaction_eV ")))
    header = baseline.split(point_lines[0])[0].replace(f"steps {steps}", "steps 3")
    rows = [f"point {k} {k/3:.17g} {random+(k/3)**3:.17g} {0.027 if k else 0}" for k in range(4)]
    summary.write_text(header+"\n".join(rows)+"\nend_ce_coupling\n")
    run(stat, level)
    odd = list(map(float, data_rows(integrated)[0]))
    assert isclose(odd[5], 0.25/27, abs_tol=1e-15)
    assert isclose(odd[7], 0.001*sqrt(19)/8, abs_tol=1e-15)
    summary.write_text(baseline)

    # Compare the two paths on the same fixed Hamiltonian at the same T.
    ladder = "\n".join(f"{temperature*steps/k:.17g}" for k in range(1, steps+1))
    temperatures.write_text(ladder+"\n")
    run(mc, project, "lambda_ladder requires exactly one temperature")
    run(stat, level, "coupling integration requires exactly one temperature")
    inmc.write_text(controls.replace("4291", "5319"))
    run(mc, project)
    run(stat, level, "CE coupling and temperature-ladder outputs")
    run([*stat, "-hamiltonian", "CE"], level)
    cold = list(map(float, data_rows(level / "thermodynamics_ce.dat")[0]))
    assert cold[0] == temperature
    assert abs(cold[4]-fixed_free) < 5*hypot(cold[7], fixed_sem)+2*(abs(cold[-1])+abs(fixed_quad))

    # Evaluate the sloped ECIs at the one physical temperature, including at small lambda.
    temperatures.write_text(f"{temperature}\n")
    inmc.write_text(controls+f"lambda_ladder {steps}\n")
    named = project / "sloped model"
    named.write_text(model)
    (project / "sloped model.dT").write_text(f"{pair} 2e-5\n{triangle} -1e-5\n")
    run([*mc, "-model", named.name], project)
    coupling_stat = [*stat, "-hamiltonian", "CE_LAMBDA"]
    run(coupling_stat, level)
    sloped_free, sloped_sem, sloped_quad = validate(2e-5, -1e-5)
    assert "eci_slope_crc64 none" not in summary.read_text()
    run([*mc, "-model", named.name], project, jobs=4)
    run(coupling_stat, level)
    parallel_free, parallel_sem, parallel_quad = validate(2e-5, -1e-5)
    assert abs(parallel_free-sloped_free) < 5*hypot(parallel_sem,sloped_sem)+2*(abs(parallel_quad)+abs(sloped_quad))

    # One interval has only a trapezoid and a short chain has no block SEM.
    inmc.write_text(controls.replace("14000", "1")+"lambda_ladder 1\n")
    run(mc, project)
    run(coupling_stat, level)
    row = data_rows(integrated)[0]
    assert row[1] == "1" and row[6:8] == ["NA", "NA"] and row[-1] == "NA"
    assert float(row[5]) == float(row[8]) and isclose(float(row[5]), 0.5*float(row[4]), abs_tol=1e-15)
    for option, error in (("0", "positive integer"), ("1 /", "positive integer"),
                          ("1 extra", "Unexpected fields"), ("1\nlambda_ladder 2", "single CE-only")):
        inmc.write_text(controls+f"lambda_ladder {option}\n")
        run(mc, project, error)
