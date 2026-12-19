"""Run the compiled evaluator and match its integer columns to native observations."""

from dataclasses import dataclass
from math import isfinite, prod
from pathlib import Path
from tempfile import TemporaryDirectory

from ..paths import find_project_root
from ..run import run_script
from .data import CEFitError, TrainingData


@dataclass(frozen=True)
class Orbit:
    id: str
    order: int
    multiplicity: int
    diameter: float
    orientations: tuple[tuple[int, ...], ...]


@dataclass(frozen=True)
class FeatureBatch:
    orbits: tuple[Orbit, ...]
    rows: tuple[tuple[int, ...], ...]
    lattice: tuple[tuple[float, ...], ...]
    basis: tuple[tuple[float, ...], ...]

    def design_matrix(self, n_cells, *, selected=None, ties=None):
        """Return per-parent-cell columns and names for the NumPy solver.

        An optional selection names the orbit columns to include. Each tie
        maps a parameter name to distinct included orbit IDs.
        """
        import numpy as np

        if n_cells < 1:
            raise CEFitError("the feature matrix needs a positive parent-cell count")
        if not self.rows:
            raise CEFitError("no feature rows available for fitting")
        indices = {orbit.id: i for i, orbit in enumerate(self.orbits)}
        names = list(indices if selected is None else selected)
        if not names or len(set(names)) != len(names) or set(names) - indices.keys():
            raise CEFitError("selected CE columns must be distinct known orbit IDs")
        combined = {}
        used = set()
        for name, members in (ties or {}).items():
            members = tuple(members)
            if (name in indices or len(members) < 2 or len(set(members)) != len(members)
                    or set(members) - set(names) or used.intersection(members)):
                raise CEFitError(f"invalid CE tie {name!r}")
            combined[name] = members
            used.update(members)

        columns = {name: (name,) for name in names if name not in used}
        columns.update(combined)
        matrix = np.asarray(self.rows, dtype=np.float64)
        design = np.column_stack([matrix[:, [indices[member] for member in members]].sum(axis=1)
                                  for members in columns.values()])
        return design / n_cells, tuple(columns)


def evaluate_features(project, data: TrainingData, ince, *, catalogue_only=False) -> FeatureBatch:
    """Return integer sums in observation order, or request only the basis."""
    observations = () if catalogue_only else data.require_observations()
    return _compiled_batch(project, ince, observations,
                           lambda handle, keys: _read_batch(handle, data, keys))


def evaluate_model(project, model, observations):
    """Read a portable CE model in Fortran and return total energies in eV."""
    return _compiled_batch(project, model, observations, _read_predictions, mode=("predict",))


def _compiled_batch(project, source, observations, read, *, mode=()):
    root = find_project_root(project)
    observations = tuple(observations)
    keys = [(row.level, row.index) for row in observations]
    if len(set(keys)) != len(keys):
        raise CEFitError("duplicate CE observations")
    with TemporaryDirectory(prefix="sod-ce-") as scratch:
        request = Path(scratch) / "request"
        response = Path(scratch) / "response"
        with request.open("w") as handle:
            print("SOD_CE_REQUEST 1", len(keys), sep="\n", file=handle)
            for row in observations:
                print(row.level, row.index, len(row.positions), *row.positions, file=handle)
        run_script("sod_cefeatures.sh", [Path(source).resolve(), request, response, *mode], cwd=root,
                   say=lambda _: None)
        with response.open() as handle:
            return read(handle, keys)


def _read_predictions(handle, keys):
    if handle.readline().strip() != "SOD_CE_PREDICTIONS 1":
        raise CEFitError("unsupported compiled CE prediction version")
    rows = {}
    expected = set(keys)
    try:
        for line in handle:
            level, index, energy = line.split()
            key = level, int(index)
            value = float(energy)
            if key not in expected or key in rows or not isfinite(value):
                raise ValueError(f"invalid prediction for {level}/{index}")
            rows[key] = value
        if rows.keys() != expected:
            raise ValueError("missing predictions")
    except ValueError as exc:
        raise CEFitError(f"invalid compiled CE predictions: {exc}") from exc
    return tuple(rows[key] for key in keys)


def _read_batch(handle, data, keys) -> FeatureBatch:
    lines = iter(handle)
    try:
        if next(lines).strip() != "SOD_CE_FEATURES 2":
            raise ValueError("unsupported version")
        a, b, c, start, sites, width, count = map(int, next(lines).split())
        if (min(a, b, c) < 1 or (a, b, c) != data.repeats
                or prod((a, b, c)) != data.n_cells or start != data.first_site
                or sites != data.n_sites or count != len(keys) or width < 2):
            raise ValueError("geometry or dimensions disagree with discovery")
        lattice = tuple(tuple(map(float, next(lines).split())) for _ in range(3))
        basis = tuple(tuple(map(float, next(lines).split())) for _ in range(sites // data.n_cells))
        if any(len(row) != 3 or not all(map(isfinite, row)) for row in (*lattice, *basis)):
            raise ValueError("invalid parent geometry")
        orbits = []
        names = set()
        for column in range(width):
            name, order, multiplicity, diameter = next(lines).split()
            order, multiplicity, diameter = int(order), int(multiplicity), float(diameter)
            if (name in names or multiplicity < 1 or not isfinite(diameter) or diameter < 0
                    or (column < 2 and (name, order) != (("constant", 0), ("point", 1))[column])
                    or (column >= 2 and not 2 <= order <= 6)
                    or (column < 2 and multiplicity != (1, sites // data.n_cells)[column])):
                raise ValueError(f"invalid orbit metadata for {name}")
            names.add(name)
            orientations = ()
            if column >= 2:
                orientations = tuple(tuple(map(int, next(lines).split())) for _ in range(multiplicity))
                if (len(set(orientations)) != multiplicity
                        or any(len(row) != 4 * order
                               or any(not 1 <= site <= sites // data.n_cells for site in row[::4])
                               for row in orientations)):
                    raise ValueError(f"invalid orientation for {name}")
            orbits.append(Orbit(name, order, multiplicity, diameter, orientations))
        expected = set(keys)
        rows = {}
        maxima = tuple(data.n_cells * orbit.multiplicity for orbit in orbits)
        for _ in range(count):
            level, index, *fields = next(lines).split()
            key = level, int(index)
            if key in rows or key not in expected or len(fields) != width:
                raise ValueError(f"unexpected or malformed row {level}/{index}")
            values = tuple(map(int, fields))
            if values[0] != data.n_cells or any(
                    abs(value) > maximum or (maximum - value) % 2
                    for value, maximum in zip(values, maxima)):
                raise ValueError(f"invalid spin sums for {level}/{index}")
            rows[key] = values
        if next(lines, None) is not None:
            raise ValueError("surplus rows")
    except (StopIteration, ValueError) as exc:
        raise CEFitError(f"invalid compiled CE response: {exc or 'truncated data'}") from exc
    return FeatureBatch(tuple(orbits), tuple(rows[key] for key in keys), lattice, basis)
