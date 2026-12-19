"""Validate CE probe histograms against enumeration and the snapshot stream."""
from itertools import combinations, product
from math import comb, exp, isclose, sqrt
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

root = Path(sys.argv[1]).resolve()
bin_dir = Path(sys.argv[2]) if len(sys.argv) > 2 else root / "bin"
kb = 8.617333262e-5
repeats = (3, 4, 5)
cells = list(product(*(range(count) for count in repeats)))
nsites = len(cells)
model = """SOD_CE_MODEL 1
Ni Mg absolute
1 1
1 0 0
0 1 0
0 0 1
0 0 0
0 0
orbit_1_0_0_0_1_1_0_0 2 1 -0.009
1 0 0 0 1 1 0 0
"""


def links(axis):
    neighbours = []
    for cell in cells:
        step = list(cell)
        step[axis] = (step[axis]+1) % repeats[axis]
        neighbours.append((cells.index(cell), cells.index(tuple(step))))
    return neighbours


def counts(occupied, neighbours):
    bins = [0, 0, 0]
    for a, b in neighbours:
        bins[(a in occupied)+(b in occupied)] += 1
    return bins


def exact(temperature, interactions, measurements):
    histogram = [0.0]*3
    norm = 0.0
    for sites in combinations(range(nsites), 2):
        occupied = set(sites)
        pair_counts = counts(occupied, interactions)
        energy = -0.009*(nsites-2*pair_counts[1])
        weight = exp(-energy/(kb*temperature))
        norm += weight
        for i, count in enumerate(counts(occupied, measurements)):
            histogram[i] += weight*count/nsites
    return [value/norm for value in histogram]


def histograms(path):
    data = {}
    for line in path.read_text().splitlines():
        fields = line.split()
        if fields[0] == "environment":
            _, species, _, _, z, _, probes = fields
            assert z == "2" and int(probes) == nsites
            data[species] = []
        elif fields[0] == "env_hist":
            _, n, mean, sem, random = fields
            data[species].append((int(n), float(mean), float(sem), float(random)))
    return data


with TemporaryDirectory() as tmp:
    project = Path(tmp)
    # Probe Ca precedes the active Ni sites, while probe Zn follows them.
    (project / "INSOD").write_text(
        "Probe test\n1 1 1 90 90 90\n3\nCa Ni Zn\n1 1 1\n"
        "0.5 0 0\n0 0 0\n0 0.5 0\n3 4 5\n2\n2\nMg Ni\n-1\n")
    shutil.copyfile(root / "sgo/001.sgo", project / "SGO")
    (project / "ce.model").write_text(model)
    (project / "TEMPERATURES").write_text("300\n900\n")
    inmc = "0\n6000\nrandom\n0\n500\n0\n4242\nhamiltonian CE\nn_meas 6\n"
    (project / "INMC").write_text(inmc + "environment Ca 0.51\nenvironment Zn 0.51\nsnapshots 6\n")
    options = dict(cwd=project, env=dict(os.environ, TERM="dumb", SOD_PYTHON="/missing"),
                   text=True, stdout=subprocess.DEVNULL)
    subprocess.run([bin_dir / "sod_mc.sh"], check=True, **options)

    for temperature in (300, 900):
        dest = project / f"n02/MCT_{temperature}K/CE"
        summary = histograms(dest / "OUTMC")
        raw = (dest / "SNAPSHOTS").read_text().splitlines()
        assert raw[0].startswith(f"Metropolis ensemble ({temperature}.0 K): 1000 configurations")
        assert raw[0].endswith("sum_degeneracies = 1000")
        assert raw[1].strip() == "60 Ni sites -> 2 Mg 58 Ni"
        occupied = []
        for expected, row in enumerate(raw[3:], 1):
            index, visits, *sites = map(int, row.split())
            assert index == expected and visits == 1 and len(sites) == 2
            assert sites == sorted(set(sites)) and min(sites) >= 61 and max(sites) <= 120
            occupied.append({i-61 for i in sites})
        assert len(occupied) == 1000 and len({tuple(sorted(occ)) for occ in occupied}) < len(occupied)

        cif = (dest / "mc_supercell.cif").read_text().splitlines()
        start = cif.index("_atom_site_fract_z")+1
        atoms = [line.split() for line in cif[start:]]
        assert len(atoms) == 3*nsites
        for species, offset in (("Ca", (0.5, 0, 0)), ("Ni", (0, 0, 0)), ("Zn", (0, 0.5, 0))):
            begin = ("Ca", "Ni", "Zn").index(species)*nsites
            for row, cell in zip(atoms[begin:begin+nsites], cells):
                assert row[1] == species
                assert all(isclose(float(f), (x+d)/r, abs_tol=1e-7)
                           for f,x,d,r in zip(row[2:],cell,offset,repeats))

        for species, axis in (("Ca", 0), ("Zn", 1)):
            measured = links(axis)
            sampled_bins = [counts(sites, measured) for sites in occupied]
            replay = [sum(row[n] for row in sampled_bins) for n in range(3)]
            reference = exact(temperature, links(0), measured)
            assert isclose(sum(row[1] for row in summary[species]), 1, abs_tol=1e-12)
            for n, mean, sem, random in summary[species]:
                assert isclose(mean, replay[n]/(1000*nsites), abs_tol=1e-12)
                assert abs(mean-reference[n]) < 0.002
                blocks = [sum(row[n] for row in sampled_bins[b*62:(b+1)*62])/(62*nsites)
                          for b in range(16)]
                average = sum(blocks)/16
                expected_sem = sqrt(sum((block-average)**2 for block in blocks)/(16*15))
                assert isclose(sem, expected_sem, abs_tol=1e-12)
                assert isclose(random, comb(2,n)*comb(nsites-2,2-n)/comb(nsites,2), abs_tol=1e-14)

    # A probe cutoff at half the shortest repeat could count periodic images twice.
    (project / "INMC").write_text(inmc+"environment Ca 1.5\n")
    refused = subprocess.run([bin_dir / "sod_mc.sh"], stderr=subprocess.PIPE, **options)
    assert refused.returncode != 0 and "half-width" in refused.stderr

    # A second Ca site near a single Ni changes the coordination of that probe.
    insod = project / "INSOD"
    insod.write_text(insod.read_text().replace("Ca Ni Zn\n1 1 1\n0.5 0 0\n",
                                               "Ca Ni Zn\n2 1 1\n0.5 0 0\n0.2 0 0\n"))
    (project / "INMC").write_text(inmc+"environment Ca 0.51\n")
    refused = subprocess.run([bin_dir / "sod_mc.sh"], stderr=subprocess.PIPE, **options)
    assert refused.returncode != 0 and "coordination differs" in refused.stderr
