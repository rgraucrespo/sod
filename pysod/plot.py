"""Figures for what SOD computes.

The first of them is the one an average structure asks for: a site that is 40%
Al and 60% Fe cannot be drawn as an atom, and drawing it as whichever species
won is the mistake the picture exists to avoid.  So a mixed site is drawn as a
pie: one wedge per species, sized by its occupancy, and an unfilled wedge where
a vacancy is.

    from pysod import plot, sod2cif
    average = sod2cif.average(project / "n04", 900.0)
    plot.average_structure(average)          # matplotlib: layers, on a page
    plot.average_structure_3d(average)       # plotly: rotatable, in a notebook

Matplotlib and plotly are the only things here that are not standard library,
and each is imported inside the function that needs it rather than at the top:
everything else in ``pysod`` works without either, and a missing plotting
library should be an actionable message from the one call that wanted it rather
than an ImportError from ``import pysod.plot``.

The 3D view is drawn here rather than handed to a structure viewer because the
obvious candidate does not work: crystal-toolkit renders partial occupancy
properly, but its Jupyter integration is a JupyterLab 3 extension that does not
build against JupyterLab 4. Plotly's ``notebook`` renderer embeds its own
javascript in the cell output and needs no extension at all, which is why a
sphere cut into wedges is assembled from surface patches here.

One panel per layer, because a projection of a three-dimensional cell puts
atoms on top of each other -- in a perovskite the A site and one oxygen sit at
the same place viewed down **c**, and the B site hides behind nothing at all.
Slicing by the projection coordinate is what makes the picture readable, and it
is also how a crystallographer would draw it by hand.
"""

from __future__ import annotations

from pathlib import Path

import pysod.symmetry as symmetry

# Deliberately not a per-element table. SOD is used on anything, and a
# half-finished colour scheme for the elements somebody happens to study is
# worse than a consistent cycle: the legend says which is which.
DEFAULT_CYCLE = (
    "#4878d0", "#ee854a", "#6acc64", "#d65f5f", "#956cb4",
    "#8c613c", "#dc7ec0", "#797979", "#d5bb67", "#82c6e2",
)
VACANCY_FACE = "none"
AXES = {"a": 0, "b": 1, "c": 2}


def _require_matplotlib():
    try:
        import matplotlib.pyplot as plt
        from matplotlib.patches import Circle, Wedge
    except ImportError as exc:
        raise ImportError(
            f"{exc}\n"
            "pysod.plot needs matplotlib, which the rest of pysod does not.\n"
            "Install it with: $SOD_PYTHON -m pip install matplotlib"
        ) from None
    return plt, Circle, Wedge


def _species_of_atoms(parent) -> list[int]:
    """Species index of each asymmetric-unit atom, from the INSOD's counts."""
    return [index for index, count in enumerate(parent.natsp0) for _ in range(count)]


def site_occupancies(result, cutoff: float = 0.0) -> list[tuple]:
    """Every atom of the parent cell as ``(coord, [(element, fraction), ...])``.

    The asymmetric unit is expanded by the parent's own operators -- the same
    transcription of ``build_supercell`` that ``combsod`` uses, so the atom
    count agrees with the supercell SOD actually enumerated -- and each image
    inherits the occupancies of the asymmetric-unit atom that generated it.

    Fractions that do not reach 1 are a vacancy, and are left short on purpose:
    the caller draws the gap.
    """
    parent = result.parent
    species = _species_of_atoms(parent)
    expansion = symmetry.expand(parent.coords, species, result.operators, 1, 1, 1)

    mixed = {entry.parent_atom: entry for entry in result.orbits}
    sites = []
    for coord, source in zip(expansion.kept_coords, expansion.origin):
        entry = mixed.get(source)
        if entry is None:
            symbol = parent.symbols[species[source]]
            sites.append((coord, [(sod2cif_element(symbol), 1.0)]))
            continue
        parts = [
            (sod2cif_element(substituent), occupancy)
            for substituent, occupancy in sorted(entry.occupancies.items())
            if occupancy >= cutoff and not _is_vacancy(substituent)
        ]
        if entry.remaining_occupancy >= cutoff and not _is_vacancy(entry.remaining):
            parts.append((sod2cif_element(entry.remaining), entry.remaining_occupancy))
        sites.append((coord, parts))
    return sites


def _is_vacancy(symbol: str) -> bool:
    import pysod.sod2cif as sod2cif

    return sod2cif._is_vacancy(symbol)


def sod2cif_element(symbol: str) -> str:
    """The plain element behind an INSOD symbol (``@H2O`` and ``%`` prefixes)."""
    import pysod.sod2cif as sod2cif

    return sod2cif.element_symbol(symbol)


def average_structure(result, *, axis: str = "c", cutoff: float = 0.0,
                      colors: dict | None = None, radius: float = 0.14,
                      panel: float = 3.0, save: Path | str | None = None):
    """Draw the average structure, one panel per layer, mixed sites as pie slices.

    *result* is a :class:`pysod.sod2cif.Average`.  *axis* is the projection
    axis, so ``"c"`` looks down **c** and panels are layers of constant *z*.
    *colors* maps an element to a colour and overrides the default cycle.
    Returns the figure, and also writes it to *save* when given.

    The wedges are the whole point, so they are drawn from the occupancies
    directly rather than from a rounded label: a site 0.499 Al is visibly not
    half, and a vacancy leaves an unfilled arc rather than a full circle of
    something else.
    """
    plt, Circle, Wedge = _require_matplotlib()

    if axis not in AXES:
        raise ValueError(f"axis must be one of {', '.join(AXES)}, not {axis!r}")
    normal = AXES[axis]
    horizontal, vertical = [index for index in (0, 1, 2) if index != normal]
    names = "abc"

    sites = site_occupancies(result, cutoff=cutoff)
    elements = sorted({element for _, parts in sites for element, _ in parts})
    palette = dict(zip(elements, DEFAULT_CYCLE))
    palette.update(colors or {})

    layers: dict[float, list] = {}
    for coord, parts in sites:
        layers.setdefault(round(coord[normal], 6), []).append((coord, parts))

    keys = sorted(layers)
    figure, axes = plt.subplots(
        1, len(keys), figsize=(panel * len(keys), panel + 0.6), squeeze=False)
    for cell_axis, key in zip(axes[0], keys):
        cell_axis.add_patch(plt.Rectangle((0, 0), 1, 1, fill=False,
                                          edgecolor="0.55", linewidth=1.0))
        for coord, parts in layers[key]:
            # A site on a cell edge belongs to every cell that shares it, so it
            # is drawn at each equivalent corner: without this a perovskite's A
            # site appears once instead of at all four corners, and the picture
            # looks like a different structure.
            u, v = coord[horizontal], coord[vertical]
            positions = {(u, v)}
            for du in ((0.0, 1.0) if abs(u) < 1e-6 else (0.0,)):
                for dv in ((0.0, 1.0) if abs(v) < 1e-6 else (0.0,)):
                    positions.add((u + du, v + dv))
            for x, y in sorted(positions):
                start = 90.0
                for element, fraction in parts:
                    if fraction <= 0.0:
                        continue
                    extent = 360.0 * fraction
                    if abs(fraction - 1.0) < 1e-9:
                        cell_axis.add_patch(Circle(
                            (x, y), radius, facecolor=palette.get(element, "0.7"),
                            edgecolor="0.25", linewidth=0.6, zorder=3))
                    else:
                        cell_axis.add_patch(Wedge(
                            (x, y), radius, start - extent, start,
                            facecolor=palette.get(element, "0.7"),
                            edgecolor="0.25", linewidth=0.6, zorder=3))
                    start -= extent
                if sum(fraction for _, fraction in parts) < 1.0 - 1e-9:
                    # The rest is vacancy: an open arc, so the eye reads absence
                    # rather than a species that is not there.
                    cell_axis.add_patch(Circle(
                        (x, y), radius, facecolor=VACANCY_FACE,
                        edgecolor="0.25", linewidth=0.6, linestyle=":", zorder=2))
        cell_axis.set_xlim(-0.25, 1.25)
        cell_axis.set_ylim(-0.25, 1.25)
        cell_axis.set_aspect("equal")
        cell_axis.set_xlabel(names[horizontal])
        cell_axis.set_ylabel(names[vertical])
        cell_axis.set_title(f"{names[normal]} = {key:g}", fontsize=10)
        cell_axis.set_xticks([0, 0.5, 1])
        cell_axis.set_yticks([0, 0.5, 1])

    handles = [plt.Line2D([], [], marker="o", linestyle="", markersize=8,
                          markerfacecolor=palette.get(element, "0.7"),
                          markeredgecolor="0.25", label=element)
               for element in elements]
    figure.legend(handles=handles, loc="lower center", ncol=max(1, len(elements)),
                  frameon=False, bbox_to_anchor=(0.5, -0.02))
    figure.suptitle(
        f"Average structure, {result.level} at {result.label}"
        f"  ({result.mode}, parent cell)", fontsize=11)
    figure.tight_layout(rect=(0, 0.04, 1, 1))
    if save is not None:
        figure.savefig(save, dpi=160, bbox_inches="tight")
    return figure


# ── the same thing in three dimensions, rotatable ────────────────────────────


def _require_plotly():
    try:
        import plotly.graph_objects as go
    except ImportError as exc:
        raise ImportError(
            f"{exc}\n"
            "pysod.plot.average_structure_3d needs plotly.\n"
            "Install it with: $SOD_PYTHON -m pip install plotly"
        ) from None
    return go


def _sphere_sector(centre, radius, phi0, phi1, rings: int = 14, bands: int = 10):
    """A patch of a sphere between two azimuths, as x/y/z grids for a surface.

    A wedge of a sphere rather than a wedge of a disc: seen from any direction
    the visible fraction of the surface is the occupancy, which is the whole
    point of drawing it this way instead of colouring the site by its majority
    species.
    """
    import math

    thetas = [math.pi * index / (rings - 1) for index in range(rings)]
    phis = [phi0 + (phi1 - phi0) * index / (bands - 1) for index in range(bands)]
    x, y, z = [], [], []
    for theta in thetas:
        sin_t, cos_t = math.sin(theta), math.cos(theta)
        x.append([centre[0] + radius * sin_t * math.cos(phi) for phi in phis])
        y.append([centre[1] + radius * sin_t * math.sin(phi) for phi in phis])
        z.append([centre[2] + radius * cos_t for _ in phis])
    return x, y, z


def _cell_edges(vectors):
    """The twelve edges of the parallelepiped, as one broken Scatter3d line."""
    import itertools

    corners = {}
    for bits in itertools.product((0, 1), repeat=3):
        corners[bits] = tuple(
            sum(bits[axis] * vectors[axis][component] for axis in range(3))
            for component in range(3)
        )
    xs, ys, zs = [], [], []
    for start, end in itertools.combinations(corners, 2):
        if sum(abs(a - b) for a, b in zip(start, end)) != 1:
            continue                      # not an edge: a face or body diagonal
        for point in (corners[start], corners[end], (None, None, None)):
            xs.append(point[0]); ys.append(point[1]); zs.append(point[2])
    return xs, ys, zs


def average_structure_3d(result, *, cutoff: float = 0.0, colors: dict | None = None,
                         radius: float = 0.55, opacity: float = 1.0,
                         save: Path | str | None = None, show: bool = False):
    """The average structure in 3D, rotatable, mixed sites cut into wedges.

    Each site is a sphere; a mixed site is cut into azimuthal sectors, one per
    species, each spanning its occupancy.  A vacancy is left as a gap in the
    sphere rather than filled with anything, so absence looks like absence.

    Returns a plotly ``Figure``.  In JupyterLab, display it with
    ``figure.show(renderer="notebook")``: that renderer embeds plotly's
    javascript in the output and needs no JupyterLab extension, which matters
    because the obvious alternative -- crystal-toolkit's own viewer -- is a
    JupyterLab 3 extension and does not build against JupyterLab 4.
    """
    import math

    go = _require_plotly()
    import pysod.cell as cellparams

    vectors = cellparams.lattice_vectors(result.parent.cell)
    sites = site_occupancies(result, cutoff=cutoff)
    elements = sorted({element for _, parts in sites for element, _ in parts})
    palette = dict(zip(elements, DEFAULT_CYCLE))
    palette.update(colors or {})

    figure = go.Figure()
    xs, ys, zs = _cell_edges(vectors)
    figure.add_trace(go.Scatter3d(
        x=xs, y=ys, z=zs, mode="lines", line=dict(color="rgb(140,140,140)", width=2),
        hoverinfo="skip", showlegend=False, name="cell"))

    for coord, parts in sites:
        # A site on a face, edge or corner belongs to every cell that shares it.
        images = {coord}
        for axis in range(3):
            if abs(coord[axis]) < 1e-6:
                images |= {tuple(value + (1.0 if index == axis else 0.0)
                                 for index, value in enumerate(image))
                           for image in images}
        for image in sorted(images):
            centre = cellparams.to_cartesian(image, vectors)
            start = math.pi / 2
            for element, fraction in parts:
                if fraction <= 0.0:
                    continue
                span = 2 * math.pi * fraction
                x, y, z = _sphere_sector(centre, radius, start - span, start)
                colour = palette.get(element, "#b0b0b0")
                figure.add_trace(go.Surface(
                    x=x, y=y, z=z, showscale=False, opacity=opacity,
                    colorscale=[[0, colour], [1, colour]], surfacecolor=[[0] * len(x[0])] * len(x),
                    hovertemplate=f"{element} {fraction:.3f}<extra></extra>",
                    name=element, showlegend=False))
                start -= span

    # Surfaces carry no usable legend entry, so the legend is drawn from
    # invisible markers -- one per element, in the same colours.
    for element in elements:
        figure.add_trace(go.Scatter3d(
            x=[None], y=[None], z=[None], mode="markers", name=element,
            marker=dict(size=8, color=palette.get(element, "#b0b0b0")),
            hoverinfo="skip", showlegend=True))

    figure.update_layout(
        title=f"Average structure, {result.level} at {result.label}"
              f"  ({result.mode}, parent cell)",
        scene=dict(aspectmode="data",
                   xaxis_title="x / A", yaxis_title="y / A", zaxis_title="z / A"),
        margin=dict(l=0, r=0, t=40, b=0), legend=dict(itemsizing="constant"))
    if save is not None:
        path = Path(save)
        if path.suffix == ".html":
            figure.write_html(path, include_plotlyjs="cdn")
        else:
            try:
                figure.write_image(path)
            except Exception as exc:       # kaleido, and its browser, or nothing
                raise RuntimeError(
                    f"plotly could not write {path}: {exc}\n"
                    "Static export needs kaleido and a browser it can drive. "
                    "Saving to a .html file needs neither, and stays rotatable."
                ) from None
    if show:
        figure.show(renderer="notebook")
    return figure


__all__ = ["average_structure", "average_structure_3d", "site_occupancies",
           "DEFAULT_CYCLE", "AXES"]
