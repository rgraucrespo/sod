"""Join native ENSEMBLE occupations and sparse total energies by configuration ID."""

from dataclasses import dataclass
from math import isfinite, prod
from pathlib import Path
import re

from .. import ensemble, insod, symmetry
from ..paths import LEVEL_RE, find_project_root, levels_of


class CEFitError(ValueError):
    """An input or model cannot be used for CE fitting."""


@dataclass(frozen=True)
class Observation:
    level: str
    index: int
    positions: tuple[int, ...]  # global 1-based ENSEMBLE atom indices
    energy: float              # total eV
    sigma: float | None        # total eV


@dataclass(frozen=True)
class Coverage:
    level: str
    enumerated: int | None
    labelled: int
    selected: int
    without_energy: int


@dataclass(frozen=True)
class TrainingData:
    parent: str
    substituent: str
    n_sites: int
    first_site: int
    n_cells: int
    repeats: tuple[int, int, int]
    observations: tuple[Observation, ...]
    coverage: tuple[Coverage, ...]
    missing_requested: tuple[str, ...]

    def require_observations(self) -> tuple[Observation, ...]:
        if self.missing_requested:
            raise CEFitError("requested configurations without usable labels: "
                             + ", ".join(self.missing_requested))
        if not self.observations:
            raise CEFitError("no labelled configurations available for fitting")
        return self.observations


def _selection(path: Path) -> dict[str, set[int]]:
    selected: dict[str, set[int]] = {}
    for line_no, line in enumerate(path.read_text().splitlines(), 1):
        entry = line.partition("#")[0].strip()
        if not entry:
            continue
        level, _, config = entry.partition("/")
        if not LEVEL_RE.fullmatch(level) or not re.fullmatch(r"c[0-9]+", config):
            raise CEFitError(f"{path}:{line_no}: expected nXX/cYY, got {entry!r}")
        index = int(config[1:])
        if index < 1:
            raise CEFitError(f"{path}:{line_no}: configuration IDs start at 1")
        selected.setdefault(level, set()).add(index)
    if not selected:
        raise CEFitError(f"{path}: empty configuration selection")
    return selected


def _indexed_values(path: Path, *, uncertainty: bool = False) -> dict[int, float]:
    values: dict[int, float] = {}
    if not path.exists():
        return values
    with path.open() as handle:
        for line_no, line in enumerate(handle, 1):
            fields = line.partition("#")[0].split()
            if not fields:
                continue
            try:
                key, token = fields
                index = int(key)
                value = float(token.replace("D", "E").replace("d", "e"))
            except ValueError as exc:
                raise CEFitError(f"{path}:{line_no}: expected a configuration ID and value") from exc
            if index < 1 or index in values:
                raise CEFitError(f"{path}:{line_no}: invalid or duplicate configuration ID {index}")
            if not isfinite(value) or (uncertainty and value <= 0):
                raise CEFitError(f"{path}:{line_no}: invalid value {token!r}")
            values[index] = value
    return values


def _occupations(path, parent, substituent, first_site, n_sites):
    data = ensemble.read(path)
    if len(data.targets) != 1:
        raise CEFitError(f"{path}: expected one substitution target")
    target = data.targets[0]
    if (target.parent != parent or target.remaining != parent or
            target.substituents not in ([substituent], []) or target.npos != n_sites or
            any(count < 0 for count in target.counts) or target.remaining_count < 0 or
            sum(target.counts) + target.remaining_count != n_sites):
        raise CEFitError(f"{path}: target species or counts disagree with INSOD and SGO")

    configurations = {}
    for row in data.configurations:
        positions = tuple(row.positions[0]) if row.positions else ()
        if (not 1 <= row.index <= data.declared_count or row.index in configurations or
                len(set(positions)) != len(positions) or
                any(not first_site <= site < first_site + n_sites for site in positions)):
            raise CEFitError(f"{path}: invalid configuration ID or positions in row {row.index}")
        configurations[row.index] = positions
    return configurations


def scan(root: Path | str = ".", levels=None, *, configs: Path | str | None = None) -> TrainingData:
    """Discover data, retaining missing requested IDs for the caller to report."""
    root = find_project_root(root)
    directories = levels_of(root, levels)
    selected = _selection(Path(configs)) if configs is not None else None
    names = {directory.name for directory in directories}
    if selected is not None and not names.intersection(selected):
        raise CEFitError("configuration list contains no entries for the requested levels")

    structure = insod.read(root / "INSOD")
    if len(structure.sptarget) != 1 or len(structure.newsymbols[0]) != 2:
        raise CEFitError("cefit requires one binary substitution target")
    target = structure.sptarget[0] - 1
    parent = structure.symbols[target]
    substituent, remaining = structure.newsymbols[0]
    if (remaining != parent or substituent == parent or
            any(symbol.startswith(("@", "%")) for symbol in (parent, substituent))):
        raise CEFitError("cefit requires two atomic species on the target sublattice")
    species = [i for i, count in enumerate(structure.natsp0) for _ in range(count)]
    expansion = symmetry.expand(structure.coords, species, symmetry.read_sgo(root / "SGO"),
                                *structure.supercell)
    n_sites = expansion.counts_supercell[target]
    first_site = 1 + sum(expansion.counts_supercell[:target])
    if n_sites < 1:
        raise CEFitError("no parent sites for the CE target")

    observations, coverage, missing = [], [], []
    for directory in directories:
        level = directory.name
        if selected is not None and level not in selected:
            continue
        energies = _indexed_values(directory / "ENERGIES")
        sigmas = _indexed_values(directory / "ERRORS", uncertainty=True)
        source = directory / "ENSEMBLE"
        requested = selected[level] if selected is not None else set(energies)
        if not source.exists() and not energies and not sigmas:
            coverage.append(Coverage(level, None, 0, 0, 0))
            missing.extend(f"{level}/c{i}" for i in sorted(requested))
            continue
        occupations = _occupations(source, parent, substituent, first_site, n_sites)
        for name, values in (("ENERGIES", energies), ("ERRORS", sigmas)):
            unknown = values.keys() - occupations.keys()
            if unknown:
                raise CEFitError(f"{directory / name}: IDs absent from ENSEMBLE: {sorted(unknown)}")
        used = requested & energies.keys()
        observations.extend(Observation(level, i, occupations[i], energies[i], sigmas.get(i))
                            for i in sorted(used))
        missing.extend(f"{level}/c{i}" for i in sorted(requested - energies.keys()))
        coverage.append(Coverage(level, len(occupations), len(energies), len(used),
                                 len(occupations) - len(energies)))
    if selected is not None and levels is None:
        for level in sorted(selected.keys() - names):
            missing.extend(f"{level}/c{i}" for i in sorted(selected[level]))
    return TrainingData(parent, substituent, n_sites, first_site, prod(structure.supercell),
                        structure.supercell, tuple(observations), tuple(coverage), tuple(missing))
