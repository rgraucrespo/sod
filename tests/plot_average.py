"""Drawing an average structure: the occupancies, not the drawing.

A picture is hard to assert about and easy to eyeball, so what is checked here
is the arithmetic behind it -- which sites exist after the parent's operators
are applied, what fractions sit on each, and that the three cases a mixed site
can be in are all handled: fully occupied, shared between species, and short of
1 because of a vacancy. Those are what make the figure right or wrong; whether
the wedges are pretty is not something a test can say.

The figure itself is built once, headless, to catch the ordinary breakages --
a renamed matplotlib argument, a layer key that is not sortable.
"""
import pathlib
import sys

sys.path.insert(0, sys.argv[1])
import matplotlib                                   # noqa: E402
matplotlib.use("Agg")

from pysod import plot, sod2cif                     # noqa: E402

ROOT = pathlib.Path(sys.argv[1])
LEVEL = ROOT / "examples" / "example04" / "n04"

if not (LEVEL / "probabilities.dat").is_file():
    print("ok")                                     # nothing to average yet
    raise SystemExit(0)

average = sod2cif.average(LEVEL, 900.0)

# ── the parent cell, expanded by its own operators ───────────────────────────

sites = plot.site_occupancies(average)
if len(sites) != 5:
    raise SystemExit(f"a 5-atom perovskite cell expanded to {len(sites)} sites")

by_coord = {tuple(round(value, 6) for value in coord): dict(parts)
            for coord, parts in sites}

# La on the corner, oxygens on the faces, and the B site shared.
if by_coord[(0.0, 0.0, 0.0)] != {"La": 1.0}:
    raise SystemExit(f"the A site is not whole: {by_coord[(0.0, 0.0, 0.0)]}")
mixed = by_coord[(0.5, 0.5, 0.5)]
if sorted(mixed) != ["Al", "Fe"]:
    raise SystemExit(f"the B site should be shared by Al and Fe: {mixed}")
if abs(mixed["Al"] - 0.5) > 1e-6 or abs(mixed["Fe"] - 0.5) > 1e-6:
    raise SystemExit(f"x = 0.5 should put half of each on the B site: {mixed}")
if abs(sum(mixed.values()) - 1.0) > 1e-9:
    raise SystemExit(f"the B site occupancies do not fill it: {mixed}")
if sum(1 for parts in by_coord.values() if list(parts) == ["O"]) != 3:
    raise SystemExit(f"expected three oxygens: {sorted(by_coord)}")

# Every fraction is a fraction. A negative or greater-than-one occupancy would
# draw a wedge sweeping the wrong way, which looks like a different structure
# rather than like an error.
for coord, parts in sites:
    for element, fraction in parts:
        if not 0.0 <= fraction <= 1.0 + 1e-9:
            raise SystemExit(f"{element} at {coord} has occupancy {fraction}")

# ── a vacancy leaves the site short, and is not filled in ────────────────────
#
# Fabricated rather than taken from an example: no committed example averages a
# vacancy, and the rule -- rows on such a site sum to less than 1 -- is the one
# sod2cif.to_structure states, so it is worth pinning here too.

class FakeOrbit:
    target = 0
    orbit = 0
    sites = 8
    parent_atom = 1
    parent_symbol = "Fe"
    occupancies = {"Al": 0.25}
    remaining = "%"                                 # a vacancy
    remaining_occupancy = 0.75

patched = sod2cif.Average(
    temperature=average.temperature, orbits=[FakeOrbit()], parent=average.parent,
    operators=average.operators, spacegroup_title=average.spacegroup_title,
    configurations=average.configurations, sum_degeneracies=average.sum_degeneracies,
    ensemble_kind=average.ensemble_kind, level=average.level,
)
holes = plot.site_occupancies(patched)
vacant = [dict(parts) for coord, parts in holes
          if tuple(round(v, 6) for v in coord) == (0.5, 0.5, 0.5)][0]
if vacant != {"Al": 0.25}:
    raise SystemExit(f"a vacancy should leave the site short, not filled: {vacant}")

# ── and the figure builds ────────────────────────────────────────────────────

figure = plot.average_structure(average, axis="c")
panels = figure.get_axes()
if len(panels) != 2:
    raise SystemExit(f"a perovskite down c has two layers, not {len(panels)}")
if not any(patch.get_facecolor() for patch in panels[1].patches):
    raise SystemExit("the layer at c = 0.5 was drawn with nothing in it")
for axis in ("a", "b"):
    plot.average_structure(average, axis=axis)
try:
    plot.average_structure(average, axis="z")
except ValueError:
    pass
else:
    raise SystemExit("an axis that is not a, b or c was accepted")

# ── and the rotatable one, when plotly is there ──────────────────────────────

try:
    import plotly                                   # noqa: F401
except ImportError:
    print("ok")                                     # plotly is a [plots] extra
    raise SystemExit(0)

figure = plot.average_structure_3d(average)

# One surface per species per site image, plus the cell outline and one legend
# marker per element. The count is not the point; what matters is that the
# mixed site really is drawn as two surfaces rather than one, because a single
# surface would mean one species had won.
surfaces = [trace for trace in figure.data if trace.type == "surface"]
legend = [trace for trace in figure.data if trace.type == "scatter3d" and trace.showlegend]
if len(legend) != 4:
    raise SystemExit(f"expected a legend entry per element, got {len(legend)}")
names = [trace.name for trace in surfaces]
if names.count("Al") != names.count("Fe") or names.count("Al") == 0:
    raise SystemExit(f"the mixed site is not split evenly into surfaces: {sorted(set(names))}")

# The wedge primitive itself: a sector has to span the azimuth it was asked
# for, measured about the site rather than about the origin, and lie on the
# sphere. Two wedges of half a turn each then close the sphere, which is what
# makes the visible fraction of the surface the occupancy.
import math

# Ranges kept inside (-pi, pi) on purpose: atan2 has a branch cut at pi, and
# testing across it would be testing the test.
centre = (1.85, 1.85, 1.85)
for phi0, phi1 in ((0.0, math.pi / 2), (-1.0, 0.5), (0.2, 2.0)):
    x, y, z = plot._sphere_sector(centre, 0.55, phi0, phi1)
    points = [(px, py, pz) for row_x, row_y, row_z in zip(x, y, z)
              for px, py, pz in zip(row_x, row_y, row_z)]
    radii = [math.dist(point, centre) for point in points]
    if max(radii) - min(radii) > 1e-9 or abs(radii[0] - 0.55) > 1e-9:
        raise SystemExit(f"the sector is not on a sphere of the given radius: {radii[:3]}")
    # Azimuth about the site, unwrapped: the poles are degenerate in phi, so
    # only points off the axis are informative.
    phis = [math.atan2(py - centre[1], px - centre[0])
            for px, py, pz in points
            if math.hypot(px - centre[0], py - centre[1]) > 1e-9]
    if abs(min(phis) - phi0) > 1e-6 or abs(max(phis) - phi1) > 1e-6:
        raise SystemExit(
            f"a sector asked for [{phi0:.3f}, {phi1:.3f}] spans "
            f"[{min(phis):.3f}, {max(phis):.3f}]")

# Saving to HTML needs nothing but plotly; a static image needs a browser, and
# asking for one without it must say so rather than raising from deep inside.
import tempfile

with tempfile.TemporaryDirectory() as directory:
    html = pathlib.Path(directory) / "view.html"
    plot.average_structure_3d(average, save=html)
    if "plotly" not in html.read_text()[:4000].lower():
        raise SystemExit("the saved HTML does not look like a plotly figure")

print("ok")
