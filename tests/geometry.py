"""Averaging relaxed geometry: the projections, against answers known by hand.

This is the delicate half of sod2cif, and what makes it delicate is that a
wrong projection produces a plausible structure rather than an error. So every
check here is against a value worked out independently -- a mean of three
numbers, an exactly vanishing component, a conserved trace -- and the inputs
are synthetic, built to have those answers, rather than taken from a
calculation whose right answer would have to come from the code being tested.

The real end-to-end case (example04's MACE-relaxed configurations) belongs in
tests/sod2cif.py, where the ensemble and its weights are.
"""
import math
import pathlib
import sys

sys.path.insert(0, sys.argv[1])
from pysod import cell as cellparams, geometry, insod, symmetry   # noqa: E402

ROOT = pathlib.Path(sys.argv[1]).resolve()
EXAMPLE = ROOT / "examples" / "example04"

CUBIC = (3.7, 3.7, 3.7, 90.0, 90.0, 90.0)


def close(a, b, tol=1e-12):
    return abs(a - b) <= tol


# ── the parent, and its site symmetries ──────────────────────────────────────

parent = insod.read(EXAMPLE / "INSOD")
operators = symmetry.read_sgo(EXAMPLE / "SGO")
rotations = symmetry.rotations_of(operators)
if len(rotations) != 48:
    raise SystemExit(f"m-3m has 48 rotations, read {len(rotations)}")

# Every site of a cubic perovskite is at a special position, so none of them can
# move in the average. That is the statement the coordinate half has to get
# right before it is trusted on a case where a site *can* move.
for coord, name, order in ((parent.coords[0], "La", 48),
                           (parent.coords[1], "B", 48),
                           (parent.coords[2], "O", 16)):
    group = geometry.site_symmetry(coord, operators)
    if len(group) != order:
        raise SystemExit(f"{name} at {coord}: site symmetry order "
                         f"{len(group)}, expected {order}")
    if geometry.allowed_rank(group) != 0:
        raise SystemExit(f"{name} at {coord} was reported as free to move")

# A group that leaves a direction free, built from its operators rather than
# found in a table: a four-fold axis along c frees only c, a single mirror
# frees the plane it lies in, and the trivial group frees everything.
four_fold = [symmetry.parse_xyz(text).rotation
             for text in ("x,y,z", "-y,x,z", "-x,-y,z", "y,-x,z")]
mirror = [symmetry.parse_xyz(text).rotation for text in ("x,y,z", "-x,y,z")]
trivial = [symmetry.parse_xyz("x,y,z").rotation]
for group, freedom in ((four_fold, 1), (mirror, 2), (trivial, 3), (rotations, 0)):
    if geometry.allowed_rank(group) != freedom:
        raise SystemExit(
            f"a group of {len(group)} rotations was given freedom "
            f"{geometry.allowed_rank(group)}, expected {freedom}")

# And the projection keeps exactly that much of a vector.
kept = geometry.project_vector((0.1, 0.2, 0.3), four_fold)
if not (close(kept[0], 0.0) and close(kept[1], 0.0) and close(kept[2], 0.3)):
    raise SystemExit(f"a four-fold axis along c kept {kept}, expected (0,0,0.3)")
kept = geometry.project_vector((0.1, 0.2, 0.3), mirror)
if not (close(kept[0], 0.0) and close(kept[1], 0.2) and close(kept[2], 0.3)):
    raise SystemExit(f"a mirror perpendicular to a kept {kept}")
if geometry.project_vector((0.1, 0.2, 0.3), trivial) != (0.1, 0.2, 0.3):
    raise SystemExit("the trivial group changed a vector")
# Projecting is projecting: doing it twice changes nothing.
once = geometry.project_vector((0.1, 0.2, 0.3), mirror)
twice = geometry.project_vector(once, mirror)
if any(not close(twice[k], once[k], 1e-15) for k in range(3)):
    raise SystemExit("the vector projection is not idempotent")

# ── integer rotations invert exactly ─────────────────────────────────────────

for rotation in rotations:
    inverse = geometry.inverse_rotation(rotation)
    product = [[sum(rotation[i][k] * inverse[k][j] for k in range(3))
                for j in range(3)] for i in range(3)]
    if product != [[1, 0, 0], [0, 1, 0], [0, 0, 1]]:
        raise SystemExit(f"inverse_rotation failed on {rotation}: {product}")

try:
    geometry.inverse_rotation(((2, 0, 0), (0, 1, 0), (0, 0, 1)))
except ValueError:
    pass
else:
    raise SystemExit("a matrix with determinant 2 was accepted as a rotation")

# ── the metric: a supercell back to the parent, and the projection ───────────

supercell_metric = symmetry.metric_tensor(
    tuple(2 * value for value in CUBIC[:3]) + CUBIC[3:])
back = geometry.parent_metric(supercell_metric, (2, 2, 2))
if not close(math.sqrt(back[0][0]), 3.7, 1e-12):
    raise SystemExit(f"a 2x2x2 supercell came back as a = {math.sqrt(back[0][0])}")

# A tetragonally distorted cell, projected onto m-3m, must come out cubic with
# the mean of the three squared lengths -- worked out here rather than read off:
# the projection averages R^T G R over the group, which permutes the diagonal.
distorted = symmetry.metric_tensor((7.8, 7.7, 7.7, 90.0, 90.0, 90.0))
projected = geometry.project_metric(distorted, rotations)
expected = (7.8 ** 2 + 7.7 ** 2 + 7.7 ** 2) / 3
for i in range(3):
    if not close(projected[i][i], expected, 1e-9):
        raise SystemExit(f"G[{i}][{i}] = {projected[i][i]}, expected {expected}")
    for j in range(3):
        if i != j and not close(projected[i][j], 0.0, 1e-12):
            raise SystemExit(f"a cubic average kept an off-diagonal {projected[i][j]}")
parameters = symmetry.cell_from_metric(projected)
if not close(parameters[0], parameters[1], 1e-9) or not close(parameters[3], 90.0, 1e-9):
    raise SystemExit(f"the projected cell is not cubic: {parameters}")
if symmetry.incompatible_operators(operators, parameters):
    raise SystemExit("the projected cell does not accept the parent's operators")
if geometry.relative_deviation(
        geometry.project_metric(projected, rotations), projected) > 1e-14:
    raise SystemExit("the metric projection is not idempotent")

# A monoclinic angle in a cubic group projects away entirely, and how much was
# removed is what the caller reports as the deviation.
skewed = symmetry.metric_tensor((7.7, 7.7, 7.7, 90.0, 93.0, 90.0))
flat = geometry.project_metric(skewed, rotations)
if not close(symmetry.cell_from_metric(flat)[4], 90.0, 1e-9):
    raise SystemExit("a 3-degree monoclinic distortion survived a cubic projection")
if geometry.relative_deviation(skewed, flat) < 0.04:
    raise SystemExit("the deviation of a 3-degree shear was reported as negligible")

# The reciprocal metric, against the cubic case where a* = 1/a.
star = geometry.inverse_metric(symmetry.metric_tensor(CUBIC))
if not close(math.sqrt(star[0][0]), 1 / 3.7, 1e-12):
    raise SystemExit(f"a* came out as {math.sqrt(star[0][0])}, expected {1/3.7}")

# ── the supercell layout matches combsod's ──────────────────────────────────

species = [index for index, count in enumerate(parent.natsp0) for _ in range(count)]
expansion = symmetry.expand(parent.coords, species, operators, *parent.supercell)
sites = geometry.supercell_sites(expansion, operators, *parent.supercell)
if len(sites) != 40:                      # 5 atoms per cell x 8 cells
    raise SystemExit(f"the 2x2x2 perovskite supercell has 40 sites, got {len(sites)}")

# combsod writes supercell.cif for the same supercell, so the coordinates can be
# checked against the Fortran rather than against this transcription of it.
supercell_cif = EXAMPLE / "supercell.cif"
if supercell_cif.is_file():
    from pysod import cif                                          # noqa: E402
    block = cif.read(supercell_cif)
    tags, rows = block.loop_with("_atom_site_fract_x")
    written = [
        tuple(float(value) for value in (row[tags.index("_atom_site_fract_x")],
                                         row[tags.index("_atom_site_fract_y")],
                                         row[tags.index("_atom_site_fract_z")]))
        for row in rows
    ]
    if len(written) != len(sites):
        raise SystemExit(f"supercell.cif holds {len(written)} atoms, "
                         f"supercell_sites built {len(sites)}")
    for index, (mine, theirs) in enumerate(zip(sites.coords, written)):
        if any(abs(mine[k] - theirs[k]) > 1e-6 for k in range(3)):
            raise SystemExit(
                f"site {index + 1}: {mine} here, {theirs} in supercell.cif -- "
                "the supercell layout does not match combsod's")

# ── the average, on displacements whose answer is known ─────────────────────

def averager():
    return geometry.Averager(sites, operators, parent.coords, parent.supercell)


ideal = list(sites.coords)

# 1. Nothing moved: the parent's own geometry averages to itself.
run = averager()
run.add(1.0, parameters=tuple(2 * v for v in CUBIC[:3]) + CUBIC[3:], coords=ideal)
result = run.result()
if result.case != "cell+coordinates":
    raise SystemExit(f"case reported as {result.case}")
if not close(result.cell[0], 3.7, 1e-9):
    raise SystemExit(f"an unrelaxed supercell averaged to a = {result.cell[0]}")
for entry in result.sites:
    if entry.moved or any(abs(entry.covariance[i][j]) > 1e-18
                          for i in range(3) for j in range(3)):
        raise SystemExit(f"atom {entry.parent_atom} moved when nothing moved")

# 2. Every La displaced by the same (d, 0, 0) in parent-cell fractions. The mean
#    is symmetry-forbidden, so it must vanish exactly -- and the *spread* must
#    not: in the full space the orbit also holds the configurations that moved
#    them along -a, b and c, so the projected second moment is d^2/3 on each
#    axis, with the trace conserved at d^2.
d = 0.01
moved = [
    tuple(coord[k] + (d / parent.supercell[k] if k == 0 else 0.0) for k in range(3))
    if sites.parent_atom[index] == 0 else coord
    for index, coord in enumerate(ideal)
]
run = averager()
run.add(1.0, coords=moved)
result = run.result()
if result.case != "coordinates":
    raise SystemExit(f"a fixed-cell run reported case {result.case}")
la = result.by_atom()[0]
if la.moved:
    raise SystemExit(f"La moved to {la.displacement} at a site that forbids it")
if not close(la.projected_away, d, 1e-12):
    raise SystemExit(f"the projected-away magnitude is {la.projected_away}, expected {d}")
for i in range(3):
    if not close(la.covariance[i][i], d * d / 3, 1e-15):
        raise SystemExit(
            f"the spread along {i} is {la.covariance[i][i]}, expected {d*d/3}")
    for j in range(3):
        if i != j and not close(la.covariance[i][j], 0.0, 1e-18):
            raise SystemExit("a cubic site got an anisotropic spread")
trace = sum(la.covariance[k][k] for k in range(3))
if not close(trace, d * d, 1e-15):
    raise SystemExit(f"the projection changed the total spread: {trace} vs {d*d}")

# The other atoms did not move, and did not acquire a spread from La's.
for entry in result.sites:
    if entry.parent_atom == 0:
        continue
    if any(abs(entry.covariance[i][j]) > 1e-18 for i in range(3) for j in range(3)):
        raise SystemExit(f"atom {entry.parent_atom} picked up La's displacement")

# 3. U_iso in angstrom^2, against the cubic identity U^11 = <u_x^2> in
#    angstrom^2: the fractional spread d^2/3 becomes (d*a)^2/3.
u_iso = geometry.isotropic_u(la.covariance, CUBIC)
if not close(u_iso, (d * 3.7) ** 2 / 3, 1e-15):
    raise SystemExit(f"U_iso = {u_iso}, expected {(d*3.7)**2/3}")
u_cif = geometry.cif_u_tensor(la.covariance, CUBIC)
if not close(u_cif[0][0], (d * 3.7) ** 2 / 3, 1e-15):
    raise SystemExit(f"U^11 = {u_cif[0][0]}, expected {(d*3.7)**2/3}")

# 4. A displacement that crosses a cell boundary is a small displacement, not a
#    journey: the minimum image has to be taken before anything is averaged.
wrapped = [
    (0.999, coord[1], coord[2]) if index == 0 and coord[0] == 0.0 else coord
    for index, coord in enumerate(ideal)
]
run = averager()
run.add(1.0, coords=wrapped)
result = run.result()
if result.largest_displacement > 0.01:
    raise SystemExit(
        f"an atom 0.001 below the origin was read as moving "
        f"{result.largest_displacement} of a cell")

# 5. The weights are used, and the pull-back is not a no-op. Two configurations
#    with opposite displacements average to nothing at equal weight and to
#    something at unequal weight -- and the something is the weighted mean.
plus = [
    tuple(coord[k] + (d / parent.supercell[k] if k == 2 else 0.0) for k in range(3))
    if sites.parent_atom[index] == 2 else coord
    for index, coord in enumerate(ideal)
]
minus = [
    tuple(coord[k] - (d / parent.supercell[k] if k == 2 else 0.0) for k in range(3))
    if sites.parent_atom[index] == 2 else coord
    for index, coord in enumerate(ideal)
]
run = averager()
run.add(0.5, coords=plus)
run.add(0.5, coords=minus)
balanced = run.result().by_atom()[2]
run = averager()
run.add(0.75, coords=plus)
run.add(0.25, coords=minus)
tilted = run.result().by_atom()[2]
# O sits at a site that forbids a displacement, so both means are zero; what
# must differ is the spread, which is smaller when one sign dominates.
if sum(balanced.covariance[k][k] for k in range(3)) <= \
        sum(tilted.covariance[k][k] for k in range(3)):
    raise SystemExit("the weights did not change the averaged spread")

# 6. A ragged run is refused rather than averaged over a subset.
run = averager()
run.add(0.5, coords=ideal)
run.add(0.5)
try:
    run.result()
except ValueError:
    pass
else:
    raise SystemExit("an average was formed from configurations missing coordinates")

run = averager()
try:
    run.add(1.0, coords=ideal[:-1])
except ValueError:
    pass
else:
    raise SystemExit("coordinates that do not cover every site were accepted")

# When the Averager is told the parent's cell, a fixed-cell relaxation is
# recognised as one: every structure carries the parent's own supercell, so
# there is no cell to average and the case says so rather than reporting the
# input back as a result.
run = geometry.Averager(sites, operators, parent.coords, parent.supercell, CUBIC)
run.add(1.0, parameters=tuple(2 * v for v in CUBIC[:3]) + CUBIC[3:], coords=moved)
result = run.result()
if result.case != "coordinates" or result.cell is not None:
    raise SystemExit(
        f"a fixed-cell relaxation reported case {result.case} with cell {result.cell}")
if not any("held the cell fixed" in note for note in result.notes):
    raise SystemExit(f"nothing said the cell was fixed: {result.notes}")
# And a relaxed cell is still averaged when it is told the same parent cell.
run = geometry.Averager(sites, operators, parent.coords, parent.supercell, CUBIC)
run.add(1.0, parameters=(7.8, 7.7, 7.7, 90.0, 90.0, 90.0), coords=moved)
result = run.result()
if result.case != "cell+coordinates" or result.cell is None:
    raise SystemExit(f"a relaxed cell was mistaken for a fixed one: {result.case}")
if not close(result.cell[0], math.sqrt((7.8 ** 2 + 2 * 7.7 ** 2) / 3) / 2, 1e-9):
    raise SystemExit(f"the averaged parent cell is {result.cell[0]}")

# is_isotropic decides whether a CIF needs an anisotropic block, and it must
# decide it from the numbers: a sphere is isotropic, a spread along one axis is
# not, and a site with no spread at all is isotropic rather than degenerate.
sphere = [[0.001 if i == j else 0.0 for j in range(3)] for i in range(3)]
uniaxial = [[0.0] * 3 for _ in range(3)]
uniaxial[2][2] = 0.002
if not geometry.is_isotropic(sphere, CUBIC):
    raise SystemExit("a spherical spread was called anisotropic")
if geometry.is_isotropic(uniaxial, CUBIC):
    raise SystemExit("a spread along c alone was called isotropic")
if not geometry.is_isotropic([[0.0] * 3 for _ in range(3)], CUBIC):
    raise SystemExit("a site with no spread should need no anisotropic block")
# In a cubic cell the fractional and Cartesian axes are parallel, so the same
# tensor in a hexagonal cell is a different question and must be asked there.
if geometry.is_isotropic(sphere, (3.0, 3.0, 5.0, 90.0, 90.0, 120.0)):
    raise SystemExit("an isotropic *fractional* tensor is not isotropic in a "
                     "hexagonal cell, and was reported as if it were")

# ── fixed cell or relaxed cell, told from the structures ────────────────────

exact = tuple(2 * value for value in CUBIC[:3]) + CUBIC[3:]
if not geometry.is_parent_cell(exact, CUBIC, (2, 2, 2)):
    raise SystemExit("an unrelaxed supercell was not recognised as the parent's")
if not geometry.is_parent_cell((7.4000001, 7.4, 7.4, 90.0, 90.0, 90.0),
                               CUBIC, (2, 2, 2)):
    raise SystemExit("a rounding difference was read as a relaxed cell")
if geometry.is_parent_cell((7.46, 7.4, 7.4, 90.0, 90.0, 90.0), CUBIC, (2, 2, 2)):
    raise SystemExit("a cell 0.8% larger was read as unrelaxed")
if geometry.is_parent_cell((7.4, 7.4, 7.4, 90.0, 91.0, 90.0), CUBIC, (2, 2, 2)):
    raise SystemExit("a 1-degree shear was read as unrelaxed")

# ── a site that really can move ────────────────────────────────────────────
#
# Everything above is a cubic perovskite, where the answer is always zero. The
# case that matters as much is a site with a free coordinate, which must come
# out as the weighted mean of what the configurations did along its own
# direction and nothing else. Built here from a four-fold axis along c, the
# site symmetry of a Wyckoff position with a free z.

free_site = geometry.SupercellSites(
    coords=[(0.0, 0.0, 0.25)],
    parent_atom=[0],
    rotation=[symmetry.parse_xyz("x,y,z").rotation],
    species=[0],
    supercell=(1, 1, 1),
)
free_ops = [symmetry.parse_xyz(text) for text in ("x,y,z", "-y,x,z", "-x,-y,z", "y,-x,z")]
run = geometry.Averager(free_site, free_ops, [(0.0, 0.0, 0.25)], (1, 1, 1))
run.add(0.25, coords=[(0.02, 0.0, 0.29)])
run.add(0.75, coords=[(0.0, -0.02, 0.27)])
entry = run.result().by_atom()[0]
if entry.freedom != 1:
    raise SystemExit(f"a four-fold site was given freedom {entry.freedom}")
if not close(entry.displacement[2], 0.25 * 0.04 + 0.75 * 0.02, 1e-12):
    raise SystemExit(
        f"the free coordinate averaged to {entry.displacement[2]}, expected "
        f"{0.25*0.04 + 0.75*0.02}")
if not (close(entry.displacement[0], 0.0, 1e-15)
        and close(entry.displacement[1], 0.0, 1e-15)):
    raise SystemExit(f"the constrained components survived: {entry.displacement}")
if entry.covariance[2][2] <= 0.0 or entry.covariance[0][0] <= 0.0:
    raise SystemExit("a site that moved was given no spread")
if not close(entry.covariance[0][0], entry.covariance[1][1], 1e-15):
    raise SystemExit("a four-fold axis left the spread anisotropic in the plane")

# And the cell conversions do not care which cell: a non-cubic one has to work
# too, which is only visible when a* is not 1/a.
hexagonal = (3.0, 3.0, 5.0, 90.0, 90.0, 120.0)
vectors = cellparams.lattice_vectors(hexagonal)
tensor = [[0.001 if i == j else 0.0 for j in range(3)] for i in range(3)]
cartesian = geometry.cartesian_tensor(tensor, hexagonal)
if cartesian[0][0] <= 0.0 or not close(cartesian[0][1], cartesian[1][0], 1e-18):
    raise SystemExit(f"a hexagonal Cartesian tensor came out wrong: {cartesian}")
if not close(geometry.isotropic_u(tensor, hexagonal),
             sum(cartesian[k][k] for k in range(3)) / 3, 1e-18):
    raise SystemExit("U_iso disagrees with the trace it is defined as")

print("ok")
