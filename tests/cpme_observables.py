"""Compare online and saved CPME observables with direct visit-count sums."""
from math import comb, exp, hypot, isclose
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

root = Path(sys.argv[1]).resolve()
bin_dir = Path(sys.argv[2]) if len(sys.argv) > 2 else root / "bin"
fixture = root / "examples/example15"


def correlations(path):
    return {fields[1]: fields for line in path.read_text().splitlines()
            if (fields := line.split()) and fields[0] == "correlation"}


def pair_instances(name, operators):
    i, j = (int(token)-1 for token in name.removeprefix("finite_pair_").split("_"))
    return {tuple(sorted((op[i], op[j]))) for op in operators}


def pair_correlation(sites, pairs):
    return sum(1 if (a in sites) == (b in sites) else -1 for a, b in pairs)/len(pairs)


with TemporaryDirectory() as work:
    project = Path(work)
    for name in ("INSOD", "SGO", "EQMATRIX", "supercell.cif", "OPERATORS"):
        shutil.copyfile(fixture / name, project / name)
    for level in ("n00", "n01", "n02", "n03", "n21", "n22", "n23", "n24"):
        (project / level).mkdir()
        for name in ("ENSEMBLE", "ENERGIES"):
            shutil.copyfile(fixture / level / name, project / level / name)
    (project / "TEMPERATURES").write_text("300\n")
    inmc = "1\n4800\nrandom\n1\n300\n0.01\n12345\n"
    (project / "INMC").write_text(inmc)
    options = dict(cwd=project, env=dict(os.environ, TERM="dumb"),
                   text=True, stdout=subprocess.DEVNULL)
    subprocess.run([bin_dir / "sod_mc.sh"], check=True, **options)
    result = project / "n12/MCT_300K/CPMEh"
    original = {name: (result / name).read_bytes() for name in ("ENSEMBLE", "ENERGIES", "MCTRACE")}
    (project / "INMC").write_text(inmc+"hamiltonian CPME\nobserve_cutoffs 3.3\nn_meas 1\nenvironment O 1.8\n")
    subprocess.run([bin_dir / "sod_mc.sh"], check=True, **options)
    for name, content in original.items():
        assert (result / name).read_bytes() == content, f"observations changed {name}"

    lines = (result / "OUTMC").read_text().splitlines()
    probe = next(row.split() for row in lines if row.startswith("environment "))
    assert probe[1] == "O" and probe[4] == "2"
    histogram = [row.split() for row in lines if row.startswith("env_hist ")]
    assert len(histogram) == 3 and isclose(sum(float(row[2]) for row in histogram), 1, abs_tol=1e-12)
    for _, n, _, _, random in histogram:
        n = int(n)
        assert isclose(float(random), comb(12,n)*comb(12,2-n)/comb(24,2), abs_tol=1e-14)

    online = correlations(result / "OUTMC")
    assert online
    # Parse the persisted symmetry mapping and independently compute the
    # correlations for each representative and either set of sample weights.
    operators = [tuple(map(int,line.split())) for line in (project / "EQMATRIX").read_text().splitlines()[1:]]
    rows = [tuple(map(int,line.split())) for line in (result / "ENSEMBLE").read_text().splitlines()[3:]]
    configs = {idx: (visits,set(sites)) for idx, visits, *sites in rows}
    trajectory = [fields for line in (result / "MCTRACE").read_text().splitlines()
                  if (fields := line.split()) and fields[0] == "prod"]
    visits_in_order = [int(fields[-1]) for fields in trajectory]
    sampled = [int(fields[-1]) for fields in trajectory if int(fields[1]) % 24 == 0]
    assert len(sampled) == 200

    (result / "ENERGIES").unlink()
    subprocess.run([bin_dir / "sod_mcobs.sh", "300", "3.3"], check=True, **{**options,"cwd":result})
    replay = correlations(result / "OUTOBS")
    assert replay.keys() == online.keys()
    for name in online:
        pairs = pair_instances(name, operators)
        means = {idx: pair_correlation(sites, pairs) for idx, (_, sites) in configs.items()}
        expected = sum(visits*means[idx] for idx,(visits,_) in configs.items()) / 4800
        expected_online = sum(means[idx] for idx in sampled)/len(sampled)
        assert isclose(float(replay[name][5]), expected, abs_tol=1e-12)
        assert isclose(float(online[name][5]), expected_online, abs_tol=1e-12)
        assert replay[name][6] == "NA"
        assert isclose(float(replay[name][5]), sum(means[idx] for idx in visits_in_order)/4800,
                       abs_tol=1e-12)

    # The 4-substitution level of this small cell can be enumerated exactly.
    # Compare canonical averages using the same CPME Hamiltonian as the MC.
    insod = project / "INSOD"
    insod.write_text(insod.read_text().replace("\n12\n", "\n4\n"))
    subprocess.run([bin_dir / "sod_comb.sh"], check=True, **options)
    subprocess.run([bin_dir / "sod_cpme.sh"], check=True, **options)
    (project / "INMC").write_text("1\n96000\nrandom\n0\n4000\n0.01\n12345\n"
                                 "hamiltonian CPME\nobserve_cutoffs 3.3\nn_meas 1\n")
    (project / "TEMPERATURES").write_text("300 # cold first\n\n# hot\n900")
    subprocess.run([bin_dir / "sod_mc.sh"], check=True, **options)
    level = project / "n04"
    ops = [tuple(map(int, line.split())) for line in
           (project / "EQMATRIX").read_text().splitlines()[1:]]
    rows = [tuple(map(int, line.split())) for line in (level / "ENSEMBLE").read_text().splitlines()[3:]]
    energies = {int(i): float(e) for i, e in
                map(str.split, (level / "CPMEh/ENERGIES").read_text().splitlines())}
    emin = min(energies.values())
    for temperature in (300, 900):
        weights = {i: count*exp(-(energies[i]-emin)/(8.617333262e-5*temperature))
                   for i, count, *_ in rows}
        observed = correlations(level / f"MCT_{temperature}K/CPMEh/OUTMC")
        assert observed
        for name, fields in observed.items():
            pairs = pair_instances(name, ops)
            exact = sum(weights[i]*pair_correlation(set(sites), pairs) for i, _, *sites in rows)
            assert isclose(float(fields[5]), exact/sum(weights.values()), abs_tol=0.012)

    def integrate(success=True):
        result = subprocess.run([bin_dir / "sod_mcstat.sh"], stderr=subprocess.PIPE,
                                **{**options, "cwd": level})
        assert (result.returncode == 0) == success, result.stderr

    integrate()
    thermo = level / "thermodynamics.dat"
    original = thermo.read_bytes()
    exact_random = sum(count*energies[i] for i, count, *_ in rows)/comb(24, 4)
    assert abs(float(thermo.read_text().splitlines()[-1].split()[1])-exact_random) < 5e-7
    diag = (level / "thermodynamics_cpme.dat").read_text().splitlines()[1:]
    assert len(diag) == 2
    for line, main in zip(diag, thermo.read_text().splitlines()[4:-1]):
        t, trap, diff, du, df, ds = map(float, line.split())
        assert abs(trap+diff-float(main.split()[2])) < 5e-7
        assert min(du, df, ds) > 0

    # On beta nodes proportional to (0,1,3), integrating the quadratic
    # through beta=3 gives F coefficients 3/4 at 900 K and 1/4 at 300 K.
    # The 300 K term in S shares that same measurement with U.
    cold, hot = [list(map(float, line.split())) for line in diag]
    assert (cold[0], hot[0]) == (300, 900)
    assert isclose(cold[4], hypot(0.75*hot[3], 0.25*cold[3]), rel_tol=1e-12)
    assert isclose(cold[5], 0.75*hypot(hot[3], cold[3])/300, rel_tol=1e-12)

    point = level / "MCT_300K/CPMEh"
    for filename in ("ENSEMBLE", "ENERGIES", "OUTMC"):
        path = point / filename
        lines = path.read_text().splitlines(keepends=True)
        saved = path.read_bytes()
        if filename == "ENSEMBLE":
            lines[3], lines[4] = lines[4], lines[3]
        elif filename == "ENERGIES":
            lines.pop()
        else:
            lines = [line for line in lines if not line.startswith("cpme_ti_v1 ")]
        path.write_text("".join(lines))
        integrate(False)
        path.write_bytes(saved)
    assert thermo.read_bytes() == original

    ladder = project / "TEMPERATURES"
    for bad in ("301\n301", "301.2\n301.8", "301\n900 junk", "301\nNaN", "301\n0"):
        ladder.write_text(bad)
        failed = subprocess.run([bin_dir / "sod_mc.sh"], stderr=subprocess.PIPE, **options)
        assert failed.returncode != 0 and not (level / "MCT_301K").exists()
        integrate(False)
    ladder.write_text("300.1\n900")
    integrate(False)

    # Change the actual Hamiltonian for just one point. Extreme asymmetry
    # should give the low-side limit without overflow.
    model = project / "cpme.model"
    model.write_text("2\n2\n0\n1\n0 0 0\n0 1 1\n2 1000\n")
    (project / "INMC").write_text("0\n2\nrandom\n0\n1\n0\n42\n")
    ladder.write_text("300")
    subprocess.run([bin_dir / "sod_mc.sh"], check=True, **options)
    accepted = next(line for line in (point / "OUTMC").read_text().splitlines() if "Accepted (prod.)" in line)
    assert "100.0 %" in accepted
    ladder.write_text("900\n300")
    integrate(False)
    subprocess.run([bin_dir / "sod_mc.sh"], check=True, **options)
    integrate()
    assert (level / "thermodynamics_cpme.dat").read_text().split().count("NA") == 6

    # A one-point fit shifts the intercept. Check fitted hybrid and hole
    # references against independently weighted complete enumerations.
    (level / "ENERGIES").write_text("1 -717.5\n")
    for choice, variant in [(2, "CPMEh"), (1, "CPME1"), (0, "CPME0")]:
        model.write_text(f"{choice}\n3\n1\n1\n0 1 1 1\n0 1 1 1\n2 -5\n")
        subprocess.run([bin_dir / "sod_cpme.sh"], check=True, **options)
        fitted = {int(i): float(e) for i, e in
                  map(str.split, (level / variant / "ENERGIES").read_text().splitlines())}
        assert abs(fitted[1]+717.5) < 1e-8
        subprocess.run([bin_dir / "sod_mc.sh"], check=True, **options)
        integrate()
        exact = sum(count*fitted[i] for i, count, *_ in rows)/comb(24, 4)
        record = (level / f"MCT_300K/{variant}/OUTMC").read_text().splitlines()[-1].split()
        assert abs(float(record[-2])-exact) < 1e-9

    (project / "n24/ENERGIES").unlink()
    for bad in ("1\n3\n0\n1\n0 1 1 1\n0 1 1 1\n2 0\n", "malformed\n",
                "2\n2\n0\n1\n0 1 1\n0 1 1\n2 NaN\n"):
        model.write_text(bad)
        failed = subprocess.run([bin_dir / "sod_mc.sh"], stderr=subprocess.PIPE, **options)
        assert failed.returncode != 0
