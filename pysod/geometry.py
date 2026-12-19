"""Averaging relaxed geometry over an ensemble, in the parent's symmetry.

``pysod.sod2cif`` averages occupancies; this is the other half of the same
average, for projects whose configurations were relaxed.  Two quantities, and a
third that follows from the second:

* the **cell**, averaged as a metric tensor;
* the **coordinates**, averaged as displacements from the parent's positions;
* their **spread**, which is what a diffraction refinement absorbs into the
  displacement parameters.

Nothing here reads a file or knows what an ensemble is: it takes relaxed cells
and coordinates with weights, and returns tensors.  Where the weights come from
is ``sod2cif``'s business, and the statistical mechanics behind them stays in
``statsod`` (see AGENTS.md) -- a weighted mean is not a solve.

Why the projections are not cosmetic
------------------------------------

A single relaxed configuration has *lower* symmetry than the parent, and
visibly so: ``examples/example04/n04/c1`` relaxes to a = 7.7616, b = c = 7.7559
angstrom, so its cell is tetragonal while the ensemble it belongs to is cubic.
The average over the whole configurational space is cubic again, because the
space is invariant under the parent group -- but SOD stores one representative
per symmetry orbit, not the whole space, and a representative alone is not.

The fix is exact rather than approximate.  A representative *m* stands for its
orbit ``{R.m}``, and the relaxed geometry of ``R.m`` is the image under ``R`` of
the relaxed geometry of *m*, since the energy landscape is invariant under the
parent group.  So averaging any geometric quantity ``f`` over the orbit is

    (1/|G|) sum_{R in G} R.f(m)

the Reynolds projection of the representative's own value -- which needs no
knowledge of which operator maps the representative to which member of its
orbit.  That is what :func:`project_metric`, :func:`project_vector` and
:func:`project_tensor` compute, and it is why the result is a crystal structure
rather than a supercell snapshot.

The group is the *supercell* group, not the parent's: for an anisotropic
supercell ``combsod`` drops the operators that mix axes with unequal
multipliers, and the degeneracies were counted with what is left, so
``symmetry.supercell_operators`` decides the group here too.

Coordinates, and where the signal actually is
---------------------------------------------

For a site whose site symmetry leaves no vector invariant -- every site of a
cubic perovskite -- the projected displacement is *exactly* zero, whatever the
individual configurations did.  This is a result, not a failure: the one-body
average of a disordered structure cannot move such an atom, and a tool that
printed the unprojected residual instead would be reporting the
representative's arbitrary choice of orbit member.  What does survive is the
**second moment**: the atoms move, they just move in symmetry-related
directions that cancel in the mean.  That spread is the static disorder a
Rietveld refinement sees, so it is reported alongside, and the magnitude thrown
away by the projection is reported too rather than hidden.

A site with a free coordinate -- pyrochlore's 48f oxygen, say -- does move, and
the projection keeps exactly the component its site symmetry allows.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from . import cell as cellparams, symmetry

Matrix = list[list[float]]

# A coordinate is "the same as" another within this, in fractional units. The
# same tolerance decides whether two relaxed cells are the same cell, relative
# to the parameter. Loose enough for a calculator's printed precision (a CONTCAR
# carries 8 digits, an ASE CIF 17) and far tighter than any real relaxation.
TOLERANCE = 1.0e-6


# ── metric tensors ───────────────────────────────────────────────────────────

def parent_metric(metric: Matrix, supercell) -> Matrix:
    """A supercell's metric tensor expressed in the parent cell's basis.

    The supercell basis is ``diag(na, nb, nc)`` times the parent's, so the
    metric -- which is quadratic in the basis -- divides by ``n_i n_j``.  Doing
    it on the metric rather than on ``a, b, c`` is what makes it valid for any
    lattice: the angles need no separate treatment because they are already in
    the off-diagonal elements.
    """
    n = [float(value) for value in supercell]
    return [[metric[i][j] / (n[i] * n[j]) for j in range(3)] for i in range(3)]


def project_metric(metric: Matrix, rotations) -> Matrix:
    """``(1/|P|) sum_R R^T G R``: the part of *G* the group allows.

    ``R^T G R`` is the same expression :func:`symmetry.incompatible_operators`
    uses to ask whether one operator is a symmetry of a lattice; averaging it
    over the group answers the constructive version of that question, which
    metric the group would accept.
    """
    rotations = list(rotations)
    if not rotations:
        raise ValueError("no rotations to project onto")
    out = [[0.0] * 3 for _ in range(3)]
    for rotation in rotations:
        # product = R^T G, then product R.
        product = [[sum(rotation[k][i] * metric[k][m] for k in range(3))
                    for m in range(3)] for i in range(3)]
        for i in range(3):
            for j in range(3):
                out[i][j] += sum(product[i][m] * rotation[m][j] for m in range(3))
    return [[value / len(rotations) for value in row] for row in out]


def relative_deviation(tensor: Matrix, reference: Matrix) -> float:
    """How far *tensor* is from *reference*, relative to the latter's scale.

    Used to report how much of an averaged metric the symmetry projection threw
    away.  A large number does not mean the projection is wrong; it means the
    relaxations left the parent's lattice type, and the user should be told
    before reading a CIF that claims the parent's symmetry.
    """
    scale = max(abs(reference[i][j]) for i in range(3) for j in range(3))
    if scale == 0.0:
        return 0.0
    worst = max(abs(tensor[i][j] - reference[i][j])
                for i in range(3) for j in range(3))
    return worst / scale


def inverse_metric(metric: Matrix) -> Matrix:
    """The reciprocal metric ``G*``, whose diagonal holds ``a*^2, b*^2, c*^2``.

    Needed for the CIF's anisotropic displacement parameters, which are
    referred to the reciprocal axes.
    """
    determinant = (
        metric[0][0] * (metric[1][1] * metric[2][2] - metric[1][2] * metric[2][1])
        - metric[0][1] * (metric[1][0] * metric[2][2] - metric[1][2] * metric[2][0])
        + metric[0][2] * (metric[1][0] * metric[2][1] - metric[1][1] * metric[2][0])
    )
    if abs(determinant) < 1.0e-30:
        raise ValueError("singular metric tensor: the cell has no volume")
    cofactor = [
        [
            metric[(i + 1) % 3][(j + 1) % 3] * metric[(i + 2) % 3][(j + 2) % 3]
            - metric[(i + 1) % 3][(j + 2) % 3] * metric[(i + 2) % 3][(j + 1) % 3]
            for j in range(3)
        ]
        for i in range(3)
    ]
    # The adjugate of a symmetric matrix is symmetric, so no transpose is needed.
    return [[cofactor[i][j] / determinant for j in range(3)] for i in range(3)]


# ── the ideal supercell ──────────────────────────────────────────────────────

@dataclass
class SupercellSites:
    """Where every supercell site is, and what generated it.

    In ``combsod``'s own order, which is what makes a configuration's structure
    file indexable by site: ``build_supercell`` writes, for each unit-cell image
    in turn, its ``na*nb*nc`` translates, with the **a** translate slowest and
    the **c** translate fastest.  So site ``(image, translate)`` is at index
    ``image * cells + translate``, and ``genersod`` writes its atoms in exactly
    that order.
    """

    coords: list[tuple[float, float, float]]        # ideal, supercell fractions
    parent_atom: list[int]                          # asymmetric-unit atom behind it
    rotation: list[tuple]                           # the operator that made its image
    species: list[int]
    supercell: tuple[int, int, int]

    def __len__(self) -> int:
        return len(self.coords)

    @property
    def atoms(self) -> list[int]:
        """The distinct asymmetric-unit atoms, in order."""
        out: list[int] = []
        for atom in self.parent_atom:
            if atom not in out:
                out.append(atom)
        return out


def supercell_sites(expansion: symmetry.Expansion, operators: list[symmetry.SymOp],
                    na: int, nb: int, nc: int) -> SupercellSites:
    """The ideal supercell an ``ENSEMBLE``'s site indices refer to.

    Built from the same :func:`symmetry.expand` the orbit attribution uses, so
    site *i* here is site *i* there and both agree with ``combsod``.  Each site
    carries the rotation of the operator that generated its unit-cell image,
    which is how a displacement measured at that site is pulled back to the
    asymmetric-unit atom it belongs to.
    """
    cells = na * nb * nc
    translations = [
        (ia / na, ib / nb, ic / nc)
        for ia in range(na) for ib in range(nb) for ic in range(nc)
    ]
    if len(translations) != cells:                  # pragma: no cover - arithmetic
        raise ValueError("supercell multipliers do not match the translate count")

    coords: list[tuple[float, float, float]] = []
    parent_atom: list[int] = []
    rotation: list[tuple] = []
    species: list[int] = []
    for image, (position, source, operator, sp) in enumerate(zip(
        expansion.kept_coords, expansion.origin, expansion.kept_operator,
        expansion.kept_species,
    )):
        for translate in translations:
            coords.append((
                translate[0] + position[0] / na,
                translate[1] + position[1] / nb,
                translate[2] + position[2] / nc,
            ))
            parent_atom.append(source)
            rotation.append(operators[operator].rotation)
            species.append(sp)
    return SupercellSites(coords=coords, parent_atom=parent_atom,
                          rotation=rotation, species=species,
                          supercell=(na, nb, nc))


# ── vectors and tensors under the group ──────────────────────────────────────

def minimum_image(delta) -> tuple[float, float, float]:
    """A fractional difference wrapped into (-1/2, 1/2].

    A relaxation can push an atom across a cell boundary, which as a raw
    subtraction looks like a displacement of almost a whole cell.  The wrap is
    the ordinary minimum-image convention, and it is safe here because a
    physical relaxation never moves an atom by half a supercell -- if one did,
    the result would be a different structure rather than a distorted one, and
    :class:`Averager` reports the largest displacement it saw so that such a
    case is visible.
    """
    out = []
    for value in delta:
        wrapped = value - math.floor(value)         # into [0, 1)
        if wrapped > 0.5:
            wrapped -= 1.0
        out.append(wrapped)
    return tuple(out)


def inverse_rotation(rotation) -> tuple:
    """The inverse of an integer rotation matrix, which is integer again.

    A space-group rotation in a lattice basis has determinant +-1, so the
    adjugate *is* the inverse and nothing leaves the integers.  Written out
    rather than taken from a linear-algebra package because this module is
    stdlib-only, and exactly because the determinant is +-1 there is no
    conditioning to worry about.
    """
    r = rotation
    determinant = (
        r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1])
        - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
        + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0])
    )
    if determinant not in (1, -1):
        raise ValueError(
            f"rotation matrix with determinant {determinant}: not a lattice "
            "symmetry, so it has no integer inverse"
        )
    adjugate = [
        [
            (r[(j + 1) % 3][(i + 1) % 3] * r[(j + 2) % 3][(i + 2) % 3]
             - r[(j + 1) % 3][(i + 2) % 3] * r[(j + 2) % 3][(i + 1) % 3]) * determinant
            for j in range(3)
        ]
        for i in range(3)
    ]
    return tuple(tuple(int(value) for value in row) for row in adjugate)


def apply_rotation(rotation, vector) -> tuple[float, float, float]:
    """``R v`` for a fractional vector: a displacement ignores the translation."""
    return tuple(
        sum(rotation[i][j] * vector[j] for j in range(3)) for i in range(3)
    )


def site_symmetry(coord, operators: list[symmetry.SymOp]) -> list[tuple]:
    """The rotations of the operators that leave *coord* where it is.

    The site symmetry group, as rotation matrices.  Membership is tested modulo
    a lattice translation, which is what ``cc`` does, because an operator that
    returns the atom to an equivalent position has returned it to the same
    atom.
    """
    out = []
    for operator in operators:
        image = [symmetry.cc(value) for value in operator.apply(coord)]
        if all(min(abs(image[k] - symmetry.cc(coord[k])),
                   1.0 - abs(image[k] - symmetry.cc(coord[k]))) < TOLERANCE
               for k in range(3)):
            out.append(operator.rotation)
    return out


def project_vector(vector, rotations) -> tuple[float, float, float]:
    """``(1/|S|) sum_S S v``: the part of *v* the group allows.

    Zero whenever the group leaves no vector invariant, which for a
    displacement means the site cannot move in the average -- the common case
    at a high-symmetry site, and a result rather than a shortcoming.
    """
    rotations = list(rotations)
    if not rotations:
        raise ValueError("no rotations to project onto")
    total = [0.0, 0.0, 0.0]
    for rotation in rotations:
        image = apply_rotation(rotation, vector)
        for k in range(3):
            total[k] += image[k]
    return tuple(value / len(rotations) for value in total)


def allowed_rank(rotations) -> int:
    """How many independent directions a site symmetry group leaves free.

    ``P = (1/|S|) sum_S S`` is the projector onto the invariant subspace, and a
    projector's rank is its trace, so this is exact arithmetic rather than a
    threshold on some trial vector.  Three means the site is unconstrained
    (site symmetry 1), zero means it cannot move at all in the average -- every
    site of a cubic perovskite -- and one or two mean it moves along an axis or
    within a plane, which is what a free coordinate in a Wyckoff position is.
    """
    rotations = list(rotations)
    if not rotations:
        raise ValueError("no rotations to project onto")
    trace = sum(
        sum(rotation[k][k] for rotation in rotations) / len(rotations)
        for k in range(3)
    )
    return int(round(trace))


def project_tensor(tensor: Matrix, rotations) -> Matrix:
    """``(1/|S|) sum_S S T S^T`` for a second-moment tensor in fractional axes.

    The mean-square displacement transforms like the outer product of two
    displacements, hence ``S T S^T`` and not the ``R^T G R`` of a metric: a
    metric is a form on vectors, a covariance is a pair of them.  Getting these
    two the wrong way round is invisible in a cubic case and wrong in every
    other, so both are written out here rather than shared.
    """
    rotations = list(rotations)
    if not rotations:
        raise ValueError("no rotations to project onto")
    out = [[0.0] * 3 for _ in range(3)]
    for rotation in rotations:
        product = [[sum(rotation[i][k] * tensor[k][m] for k in range(3))
                    for m in range(3)] for i in range(3)]
        for i in range(3):
            for j in range(3):
                out[i][j] += sum(product[i][m] * rotation[j][m] for m in range(3))
    return [[value / len(rotations) for value in row] for row in out]


def cartesian_tensor(tensor: Matrix, parameters) -> Matrix:
    """A fractional-axis tensor in angstrom^2: ``A^T T A``, rows of A the axes."""
    vectors = cellparams.lattice_vectors(parameters)
    return [
        [
            sum(vectors[k][i] * sum(tensor[k][m] * vectors[m][j] for m in range(3))
                for k in range(3))
            for j in range(3)
        ]
        for i in range(3)
    ]


def cif_u_tensor(tensor: Matrix, parameters) -> Matrix:
    """The CIF's ``U^ij``, in angstrom^2, from a fractional-axis covariance.

    CIF refers the anisotropic displacement parameters to the reciprocal axes:
    the Debye-Waller factor is ``exp(-2 pi^2 sum_ij U^ij h_i h_j a*_i a*_j)``,
    so ``U^ij = <u_i u_j> / (a*_i a*_j)`` with ``u`` in fractional coordinates.
    The cubic case is the sanity check -- ``a* = 1/a`` makes ``U^11`` equal to
    ``<u_x^2>`` in angstrom^2 -- and ``tests/geometry.py`` pins it.
    """
    reciprocal = inverse_metric(symmetry.metric_tensor(parameters))
    star = [math.sqrt(max(reciprocal[k][k], 0.0)) for k in range(3)]
    return [
        [tensor[i][j] / (star[i] * star[j]) for j in range(3)] for i in range(3)
    ]


def is_isotropic(tensor: Matrix, parameters, tolerance: float = 1.0e-3) -> bool:
    """Whether a spread is a sphere, judged in Cartesian axes.

    Decides whether a CIF needs an anisotropic block for this site or whether
    ``U_iso`` says everything.  Judged on the tensor rather than on the site
    symmetry because the tensor is what the projection produced: a cubic site
    comes out isotropic exactly, and a 4/mmm site does not, so asking the
    numbers gives the same answer as looking up the Wyckoff position without
    having to look it up.

    *tolerance* is relative to the mean eigenvalue, so a site with no spread at
    all is isotropic and a site whose axes differ in the fourth decimal is not
    reported as anisotropic on the strength of rounding.
    """
    cartesian = cartesian_tensor(tensor, parameters)
    mean = sum(cartesian[k][k] for k in range(3)) / 3.0
    if mean <= 0.0:
        return True
    for i in range(3):
        if abs(cartesian[i][i] - mean) > tolerance * mean:
            return False
        for j in range(3):
            if i != j and abs(cartesian[i][j]) > tolerance * mean:
                return False
    return True


def isotropic_u(tensor: Matrix, parameters) -> float:
    """``U_iso`` in angstrom^2: one third of the trace, in Cartesian axes."""
    cartesian = cartesian_tensor(tensor, parameters)
    return sum(cartesian[k][k] for k in range(3)) / 3.0


# ── the average itself ───────────────────────────────────────────────────────

@dataclass
class SiteGeometry:
    """One asymmetric-unit atom's averaged displacement and its spread."""

    parent_atom: int
    images: int                          # supercell sites averaged into it
    samples: int                         # (site, configuration) pairs seen
    displacement: tuple                  # projected, parent-cell fractions
    unprojected: tuple                   # before the site-symmetry projection
    covariance: Matrix                   # spread about the projected mean,
                                         # parent-cell fractional axes
    site_order: int                      # order of the site symmetry group
    freedom: int                         # directions the site symmetry leaves free

    @property
    def moved(self) -> bool:
        return any(abs(value) > TOLERANCE for value in self.displacement)

    @property
    def fixed_by_symmetry(self) -> bool:
        """The site cannot move in the average, whatever the configurations did."""
        return self.freedom == 0

    @property
    def projected_away(self) -> float:
        """The magnitude the site-symmetry projection removed, in parent fractions.

        Not an error: it is the part of the representative's own distortion that
        its orbit cancels.  Reported so that a zero displacement at a
        high-symmetry site is legible as "symmetry-forbidden" rather than as
        "nothing happened".
        """
        return math.sqrt(sum(
            (self.unprojected[k] - self.displacement[k]) ** 2 for k in range(3)
        ))


@dataclass
class GeometryAverage:
    """The averaged geometry, and what it is safe to say about it."""

    case: str                            # "parent" | "coordinates" | "cell+coordinates"
    configurations: int
    sites: list[SiteGeometry] = field(default_factory=list)
    cell: tuple | None = None            # averaged parent cell parameters
    metric: Matrix | None = None         # its metric, projected
    metric_raw: Matrix | None = None     # before the projection
    cell_deviation: float = 0.0          # how much the projection removed
    largest_displacement: float = 0.0    # in fractional units of the parent cell
    notes: list[str] = field(default_factory=list)

    @property
    def cell_averaged(self) -> bool:
        return self.cell is not None

    @property
    def coordinates_averaged(self) -> bool:
        return bool(self.sites)

    def by_atom(self) -> dict[int, SiteGeometry]:
        return {entry.parent_atom: entry for entry in self.sites}


class Averager:
    """Accumulates relaxed cells and coordinates, one configuration at a time.

    Streaming rather than batched because a level can hold thousands of
    configurations, and nothing here needs more than one at a time: the cell
    contributes its metric, and each site its displacement and the outer
    product of it.  The second moment is taken about the ensemble mean at the
    end, from ``<uu^T> - dd^T``, which is one pass rather than two.

    The caller supplies coordinates already indexed by supercell site, with
    ``None`` for a site no atom occupies -- a vacancy -- so the vacancy
    bookkeeping stays where the ``ENSEMBLE`` is read.
    """

    def __init__(self, sites: SupercellSites, operators: list[symmetry.SymOp],
                 parent_coords, supercell, parent_cell=None):
        self.sites = sites
        self.operators = operators
        self.rotations = symmetry.rotations_of(operators)
        self.parent_coords = [tuple(coord) for coord in parent_coords]
        self.supercell = tuple(int(value) for value in supercell)
        # Only to tell a fixed-cell relaxation from a variable-cell one: if
        # every configuration handed over the parent's own supercell, there is
        # no cell to average and saying so is more use than reporting the
        # input back as a result.
        self.parent_cell = tuple(parent_cell) if parent_cell is not None else None
        self.pull_back = [inverse_rotation(rotation) for rotation in sites.rotation]
        self.site_groups = {
            atom: site_symmetry(self.parent_coords[atom], operators)
            for atom in sites.atoms
        }

        self._weight = 0.0
        self._metric = [[0.0] * 3 for _ in range(3)]
        self._first: dict[int, list[float]] = {atom: [0.0, 0.0, 0.0]
                                               for atom in sites.atoms}
        self._second: dict[int, Matrix] = {
            atom: [[0.0] * 3 for _ in range(3)] for atom in sites.atoms
        }
        self._counted: dict[int, float] = {atom: 0.0 for atom in sites.atoms}
        self._samples: dict[int, int] = {atom: 0 for atom in sites.atoms}
        self._configurations = 0
        self._largest = 0.0
        self._cells = 0
        self._coords = 0
        self._relaxed_cells = 0

    # -- accumulation ---------------------------------------------------------

    def add(self, weight: float, parameters=None, coords=None) -> None:
        """One configuration's contribution.

        *parameters* is its relaxed supercell cell ``(a, b, c, alpha, beta,
        gamma)`` and *coords* its relaxed supercell fractional coordinates, in
        supercell-site order.  Either may be omitted, which is how a fixed-cell
        relaxation (no cell to average) and an unrelaxed project (nothing at
        all) are handled without a second code path.
        """
        self._configurations += 1
        self._weight += weight
        if parameters is not None:
            metric = symmetry.metric_tensor(parameters)
            for i in range(3):
                for j in range(3):
                    self._metric[i][j] += weight * metric[i][j]
            self._cells += 1
            if self.parent_cell is None or not is_parent_cell(
                    parameters, self.parent_cell, self.supercell):
                self._relaxed_cells += 1
        if coords is None:
            return
        self._coords += 1
        if len(coords) != len(self.sites):
            raise ValueError(
                f"{len(coords)} coordinates for {len(self.sites)} supercell "
                "sites; the caller must index by site, with None for a vacancy"
            )
        scale = self.supercell
        for index, position in enumerate(coords):
            if position is None:
                continue
            atom = self.sites.parent_atom[index]
            ideal = self.sites.coords[index]
            delta = minimum_image(
                (position[k] - ideal[k] for k in range(3))
            )
            # Into parent-cell fractions, where the rotations act, and where a
            # displacement is comparable between supercells of different size.
            u = tuple(delta[k] * scale[k] for k in range(3))
            self._largest = max(self._largest, math.sqrt(sum(v * v for v in u)))
            pulled = apply_rotation(self.pull_back[index], u)
            first = self._first[atom]
            second = self._second[atom]
            for i in range(3):
                first[i] += weight * pulled[i]
                for j in range(3):
                    second[i][j] += weight * pulled[i] * pulled[j]
            self._counted[atom] += weight
            self._samples[atom] += 1

    # -- the result -----------------------------------------------------------

    def result(self) -> GeometryAverage:
        """Project everything accumulated, and say which case this project is."""
        notes: list[str] = []
        cell = metric = metric_raw = None
        deviation = 0.0
        fixed_cell = bool(self._cells) and self._relaxed_cells == 0
        if self._cells and not fixed_cell:
            if self._cells != self._configurations:
                raise ValueError(
                    f"{self._cells} of {self._configurations} configurations "
                    "contributed a cell; an average over a subset would weight "
                    "the rest wrongly"
                )
            raw = [[value / self._weight for value in row] for row in self._metric]
            metric_raw = parent_metric(raw, self.supercell)
            metric = project_metric(metric_raw, self.rotations)
            deviation = relative_deviation(metric_raw, metric)
            cell = symmetry.cell_from_metric(metric)

        entries: list[SiteGeometry] = []
        if self._coords:
            if self._coords != self._configurations:
                raise ValueError(
                    f"{self._coords} of {self._configurations} configurations "
                    "contributed coordinates; an average over a subset would "
                    "weight the rest wrongly"
                )
            for atom in self.sites.atoms:
                counted = self._counted[atom]
                if counted <= 0.0:
                    continue
                group = self.site_groups[atom]
                mean = [value / counted for value in self._first[atom]]
                second = [[self._second[atom][i][j] / counted for j in range(3)]
                          for i in range(3)]
                projected = project_vector(mean, group)
                # About the *projected* mean, and projecting the second moment
                # first: over the full configurational space the average
                # displacement is `projected`, so the spread is
                # `P[<uu^T>] - d.d^T`. Subtracting the unprojected mean instead
                # would let a uniform displacement cancel itself -- eight La
                # atoms all moved by (d,0,0) would come out with no spread at
                # all, when in the full space they have a spread of d^2/3 along
                # each axis, since the orbit also contains the configurations
                # that moved them along -a, b and c.
                covariance = [
                    [value - projected[i] * projected[j]
                     for j, value in enumerate(row)]
                    for i, row in enumerate(project_tensor(second, group))
                ]
                entries.append(SiteGeometry(
                    parent_atom=atom,
                    images=sum(1 for value in self.sites.parent_atom if value == atom),
                    samples=self._samples[atom],
                    displacement=projected,
                    unprojected=tuple(mean),
                    covariance=covariance,
                    site_order=len(group),
                    freedom=allowed_rank(group),
                ))
            if cell is None:
                notes.append(
                    "coordinates averaged on the parent's cell: "
                    + ("every structure carries the parent's own supercell, so "
                       "the relaxations held the cell fixed and there is no "
                       "cell to average"
                       if fixed_cell else
                       "no cell was supplied")
                )

        if cell is not None and self._coords:
            case = "cell+coordinates"
        elif self._coords:
            case = "coordinates"
        else:
            case = "parent"

        return GeometryAverage(
            case=case,
            configurations=self._configurations,
            sites=entries,
            cell=cell,
            metric=metric,
            metric_raw=metric_raw,
            cell_deviation=deviation,
            largest_displacement=self._largest,
            notes=notes,
        )


def is_parent_cell(parameters, parent, supercell, tolerance: float = 1.0e-4) -> bool:
    """Whether a relaxed supercell is still exactly the parent's, unrelaxed.

    How case 2 (atoms relaxed, cell fixed) is told from case 3 (both relaxed),
    from the structures rather than from a flag or a calculator's name: a
    fixed-cell relaxation leaves every cell equal to ``na, nb, nc`` times the
    parent's, to the precision the structure file was written with.  The
    tolerance is relative for the lengths and absolute in degrees for the
    angles, because a cell that differs in the sixth digit differs by rounding.
    """
    expected = [parent[k] * supercell[k] for k in range(3)] + list(parent[3:6])
    for k in range(3):
        if abs(parameters[k] - expected[k]) > tolerance * expected[k]:
            return False
    for k in range(3, 6):
        if abs(parameters[k] - expected[k]) > tolerance * 90.0:
            return False
    return True


__all__ = [
    "Matrix", "TOLERANCE",
    "parent_metric", "project_metric", "relative_deviation", "inverse_metric",
    "SupercellSites", "supercell_sites",
    "minimum_image", "inverse_rotation", "apply_rotation", "site_symmetry",
    "project_vector", "project_tensor", "allowed_rank",
    "cartesian_tensor", "cif_u_tensor", "isotropic_u", "is_isotropic",
    "SiteGeometry", "GeometryAverage", "Averager", "is_parent_cell",
]
