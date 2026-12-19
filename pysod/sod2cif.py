"""sod2cif: the finite-temperature average structure of a SOD ensemble.

What it produces is the **one-body average crystal structure**, constrained to
the symmetry of the parent: for every crystallographic orbit, the thermally
averaged occupancy of each species, written as a CIF with fractional
occupancies.  That is the object to compare with a diffraction refinement.

It is not a description of the ensemble.  Two ensembles whose substituents are
correlated quite differently, but which share the same one-site occupancies,
give the same CIF.  Short-range order is invisible here by construction.

The three levels of averaging
-----------------------------

A SOD representative is a compressed description of a symmetry orbit of
configurations, so a correct average has three parts and dropping any one of
them gives a plausible wrong answer:

1. **Orbit averaging within a representative.**  The representative places its
   substituents on particular sites; its symmetry equivalents place them on
   others.  Averaging the stored representative alone would report the
   substituent on one member of an orbit and nothing on the rest.
2. **Degeneracy-weighted Boltzmann averaging between representatives** -- read
   from ``probabilities.dat``, never recomputed here (see ``pysod.probabilities``).
3. **Expression in the parent symmetry**, which is what makes the result a
   crystal structure rather than a supercell snapshot.

Step 1 costs nothing.  The supercell group acts transitively on each orbit, so
the group average of an occupation indicator collapses to a count -- the
fraction of that orbit's sites the configuration occupies (see
``pysod.eqmatrix``).  The orbits come from ``EQMATRIX``, which ``combsod``
already wrote, so no symmetry library is involved and this module runs under a
bare ``python3``.

When the answer is interesting
------------------------------

Because occupancy is uniform across an orbit, the output holds one number per
orbit.  When every substituted site of a target lies in a *single* orbit -- the
common case -- that number is the composition at every temperature, and the CIF
restates the ``INSOD``.  The tool earns its keep when substituents partition
between two or more orbits: a spinel's tetrahedral and octahedral sites, or two
targets in one project.  :attr:`Average.informative` says which case a given
project is, and the CLI says so out loud.

Occupancies only, over the parent geometry.  Averaging relaxed cells and
relaxed coordinates is deferred, and so is short-range order, which a one-body
average cannot carry; the repository's ``TODO.md`` records both and why.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import math

from . import cifwrite, ensemble as ensemble_mod, eqmatrix, geometry as geometry_mod
from . import ingc as ingc_mod, insod as insod_mod, paths
from . import probabilities as probabilities_mod, structures as structures_mod, symmetry

# A thermal occupancy is a real number; these bound floating-point drift in the
# sums, not physical disagreement.  Kept apart because they check different
# things: one that a site is full, one that the cell holds the right atoms.
OCCUPANCY_TOLERANCE = 1.0e-8
COMPOSITION_TOLERANCE = 1.0e-6

# gcstatsod solves for mu to hit a requested x, and prints the x it reached.
# Comparing that with the x the averaged occupancies give is a check across two
# computations, so it is looser than the internal ones.
GRAND_CANONICAL_X_TOLERANCE = 1.0e-6

# Two representatives are at the same energy for this purpose when they agree to
# here.  Only used to notice a tied ground state, never to merge anything.
DEGENERATE_ENERGY = 1.0e-9

# Where a relaxed configuration's geometry is looked for, in this order, when
# the caller does not name a file. relaxed.cif and relaxed_POSCAR are what
# sod_mace_run.sh -writerelaxed writes (relaxed_filename in pysod/mace/run.py);
# CONTCAR is VASP's own relaxed geometry. The input structure is deliberately
# not in the list: reading it would produce an "average" of the parent geometry
# and call it a result.
GEOMETRY_FILES = ("relaxed.cif", "relaxed_POSCAR", "CONTCAR")


class Sod2cifError(Exception):
    """Raised when an average cannot be formed, or would be wrong."""


@dataclass
class OrbitAverage:
    """One crystallographic orbit's averaged occupancies."""

    target: int                     # index into the INSOD target list
    orbit: int                      # index within that target's orbits
    sites: int                      # how many supercell sites the orbit holds
    parent_atom: int                # index into the INSOD asymmetric unit
    parent_symbol: str
    occupancies: dict[str, float]   # substituent symbol -> occupancy
    remaining: str                  # the unsubstituted species' symbol
    remaining_occupancy: float

    @property
    def substituted(self) -> float:
        return sum(self.occupancies.values())


@dataclass
class Average:
    """The result of an ensemble average, and how it was arrived at."""

    temperature: float | None
    orbits: list[OrbitAverage]
    parent: insod_mod.Insod
    operators: list
    spacegroup_title: str
    configurations: int
    sum_degeneracies: int
    ensemble_kind: str
    level: str
    mode: str = "canonical"                 # or "grand-canonical"
    levels: list[str] = field(default_factory=list)
    chemical_potential: float | None = None
    composition: float | None = None        # as gcstatsod reported it
    mean_level: float | None = None         # <n> from the weights
    weights_from: str = "statsod"           # or "degeneracies", at infinite T
    geometry: geometry_mod.GeometryAverage | None = None
    warnings: list[str] = field(default_factory=list)
    diagnostics: dict = field(default_factory=dict)

    @property
    def informative(self) -> bool:
        """Whether the occupancies say more than the composition already does.

        **At infinite temperature, never** -- in either ensemble and whatever
        the orbits.  Every arrangement is equally likely there, and that
        distribution is symmetric under permuting the target's sites, so each
        one has the same marginal occupancy: n/N canonically, x grand
        canonically.  Orbit structure cannot show through a uniform marginal.
        Checked on magnetite, whose 8a and 16d sites both come out at 1/6 at
        n04 -- the one system in this repository where a finite temperature does
        split them.

        Canonically at a finite temperature, false when every target has exactly
        one orbit: the substituent count is fixed by the level, the group
        average spreads it evenly over the orbit, and the answer is the
        composition at every temperature.

        Grand canonically at a finite temperature it is always true.  The count
        is not fixed there -- <n> moves with T and mu -- so even a single-orbit
        system gives an occupancy that is a real function of the conditions,
        which is exactly what a non-stoichiometric sample looks like refined
        from diffraction.
        """
        if self.temperature is None:
            return False
        if self.mode == "grand-canonical":
            return True
        per_target: dict[int, int] = {}
        for entry in self.orbits:
            per_target[entry.target] = per_target.get(entry.target, 0) + 1
        return len(self.orbits) > 1 and any(count > 1 for count in per_target.values()) \
            or len(per_target) > 1

    @property
    def label(self) -> str:
        return "infinite T" if self.temperature is None else f"{self.temperature:g} K"


def _species_of_atoms(parent: insod_mod.Insod) -> list[int]:
    """Species index (0-based) of each asymmetric-unit atom."""
    return [index for index, count in enumerate(parent.natsp0) for _ in range(count)]


def _is_vacancy(symbol: str) -> bool:
    return symbol.startswith("%")


def _is_molecule(symbol: str) -> bool:
    return symbol.startswith("@")


def element_symbol(symbol: str) -> str:
    """The element a CIF should carry for a SOD species label (``%O`` -> ``O``)."""
    return symbol.lstrip("%@")


def build_orbits(parent: insod_mod.Insod, blocks: list[eqmatrix.Block],
                 expansion: symmetry.Expansion) -> list[list[tuple[list[int], int]]]:
    """Per target, the orbits and the parent atom each belongs to.

    Returns, for each target, a list of ``(sites, parent_atom)``.  The
    attribution is arithmetic rather than geometric: ``build_supercell`` lays the
    supercell out as each unit-cell image followed by its translates, so a
    supercell site index determines the asymmetric-unit atom behind it.  That
    every site of an orbit agrees on that atom is checked, not assumed -- a
    disagreement would mean the supercell group and the parent group had come
    apart, and is a bug rather than a user error.
    """
    cells = parent.supercell[0] * parent.supercell[1] * parent.supercell[2]
    source = expansion.supercell_origin(cells)
    natsp = expansion.counts_supercell
    offsets = eqmatrix.offsets(natsp, parent.sptarget)

    out: list[list[tuple[list[int], int]]] = []
    for target, block in enumerate(blocks):
        expected = natsp[parent.sptarget[target] - 1]
        if block.npos != expected:
            raise Sod2cifError(
                f"EQMATRIX block {target + 1} covers {block.npos} sites but the "
                f"parent structure puts {expected} atoms of species "
                f"{parent.symbols[parent.sptarget[target] - 1]} in the supercell. "
                "The EQMATRIX and the INSOD are from different projects, or the "
                "INSOD changed after combsod ran."
            )
        entries: list[tuple[list[int], int]] = []
        for orbit in block.orbits():
            atoms = set()
            for site in orbit:
                index = site + offsets[target] - 1
                if not 0 <= index < len(source):
                    raise Sod2cifError(
                        f"target {target + 1}, site {site + 1} maps to supercell "
                        f"atom {index + 1}, which is outside the {len(source)} "
                        "atoms the parent structure generates"
                    )
                atoms.add(source[index])
            if len(atoms) != 1:
                raise Sod2cifError(
                    f"target {target + 1}: one symmetry orbit spans "
                    f"{len(atoms)} different asymmetric-unit atoms "
                    f"({sorted(a + 1 for a in atoms)}). The supercell symmetry "
                    "group and the parent operators disagree; this should not "
                    "happen and is a bug."
                )
            entries.append((orbit, atoms.pop()))
        out.append(entries)
    return out


@dataclass(frozen=True)
class Contribution:
    """One configuration's weight, and where its files are.

    The positions and the weight are all the occupancy average needs.  The
    directory and the index are what the *geometry* average needs, because a
    relaxed structure lives in ``<level>/c<index>/`` -- and in the
    grand-canonical case the configurations come from several levels at once, so
    the level cannot be inferred from the run.
    """

    positions: list[list[int]]      # per column, the substituted site indices
    weight: float
    level: Path                     # the nXX/ directory it belongs to
    index: int                      # its configuration number: the YY of cYY


@dataclass
class WeightedEnsemble:
    """Configurations and their weights, whatever ensemble they came from.

    This is the seam.  Everything above it -- reading an ``ENSEMBLE``, finding
    the weights ``statsod`` or ``gcstatsod`` computed, deciding which levels
    take part -- differs between the canonical and grand-canonical cases.
    Everything below it -- orbit averaging, the parent symmetry, the CIF -- does
    not, and does not know which it is looking at.
    """

    entries: list[Contribution]
    kind: str                       # "canonical" | "grand-canonical"
    temperature: float | None
    label: str
    targets: list                   # ensemble_mod.Target, for the symbols
    levels: list[str]               # the level directories that contributed
    configurations: int
    sum_degeneracies: int
    ensemble_kind: str              # "enumerated", "metropolis", ...
    chemical_potential: float | None = None
    composition: float | None = None        # as gcstatsod reported it
    mean_level: float | None = None         # <n> from the weights
    weights_from: str = "statsod"           # or "degeneracies", at infinite T
    warnings: list[str] = field(default_factory=list)

    @property
    def columns(self) -> list[tuple[int, int]]:
        out = []
        for t, target in enumerate(self.targets):
            for k in range(len(target.substituents)):
                out.append((t, k))
        return out


def detect_mode(directory: Path) -> str:
    """Whether *directory* is a canonical level or a grand-canonical one.

    By content, not by name.  The grand-canonical directory in this repository
    is ``examples/example05/test_gcstat/``, which does not match ``x???`` --
    ``x250/`` and ``x750/`` do -- so matching the name would fail on SOD's own
    example.  Every other post-processing script decides its mode the same way,
    by what files are present.
    """
    directory = Path(directory)
    has_ingc = (directory / "INGC").is_file()
    has_ensemble = (directory / "ENSEMBLE").is_file()
    if has_ingc and has_ensemble:
        raise Sod2cifError(
            f"{directory} holds both an INGC and an ENSEMBLE, so it is neither "
            "a composition level nor a grand-canonical directory. sod2cif runs "
            "in exactly two places: an nXX/ level (canonical) or a directory "
            "with an INGC (grand-canonical)."
        )
    if has_ingc:
        return "grand-canonical"
    if has_ensemble:
        return "canonical"
    raise Sod2cifError(
        f"{directory} has neither an ENSEMBLE nor an INGC. sod2cif runs in "
        "exactly two places:\n"
        "       an nXX/ level, averaging the canonical ensemble at fixed "
        "composition;\n"
        "       a directory with an INGC, averaging the grand-canonical "
        "ensemble at fixed mu.\n"
        "       Run sod_comb.sh and sod_stat.sh for a level, or sod_gcstat.sh "
        "for a grand-canonical directory."
    )


def _infinite_ensemble(level_dir: Path, ens) -> WeightedEnsemble:
    """The T -> infinity limit, weighted by the degeneracies alone.

    Energies drop out of the average as T -> infinity, so this one weight is
    not statistical mechanics but counting: configuration *m* stands for
    ``Omega_m`` of the arrangements in the full space, so it carries
    ``Omega_m / sum(Omega)`` of the average.  ``ENSEMBLE`` states both numbers
    on its own -- the degeneracies in its rows and their sum on line 1 -- which
    is why this is the one average available before any calculator has run.

    It is a *fallback*, not a shortcut: when ``probabilities.dat`` is there,
    ``statsod``'s own infinite-temperature block is used instead, so there is
    one authority whenever there is an authority at all.  The two agree to the
    precision statsod prints (3e-10 on example04), which ``tests/sod2cif.py``
    checks rather than assumes.
    """
    total = ens.sum_degeneracies()
    if total <= 0:
        raise Sod2cifError(
            f"{level_dir / 'ENSEMBLE'} has degeneracies summing to {total}; "
            "the infinite-temperature average would divide by zero."
        )
    entries = [
        Contribution(positions=config.positions,
                     weight=config.degeneracy / total,
                     level=level_dir, index=config.index)
        for config in ens.configurations
    ]
    return WeightedEnsemble(
        entries=entries,
        kind="canonical",
        temperature=None,
        label="infinite",
        targets=ens.targets,
        levels=[level_dir.name],
        configurations=len(ens.configurations),
        sum_degeneracies=total,
        ensemble_kind=ens.kind,
        weights_from="degeneracies",
    )


def _canonical_ensemble(level_dir: Path, temperature, warnings) -> WeightedEnsemble:
    """One level's configurations, weighted by ``statsod``.

    Except at infinite temperature with no ``statsod`` output to read, where
    the degeneracies are the whole answer -- see :func:`_infinite_ensemble`.
    """
    ensemble_path = level_dir / "ENSEMBLE"
    probabilities_path = level_dir / "probabilities.dat"
    energies_path = level_dir / "ENERGIES"
    if not probabilities_path.is_file():
        if temperature is None:
            weighted = _infinite_ensemble(
                level_dir, ensemble_mod.read(ensemble_path))
            weighted.warnings = warnings
            return weighted
        raise Sod2cifError(
            f"{probabilities_path} not found. sod2cif reads the ensemble "
            "weights statsod computed rather than recomputing them; run "
            "sod_stat.sh for this level first.\n"
            "       The infinite-temperature average is the exception: it "
            "weights by the degeneracies\n"
            "       alone, so it needs no energies and no statsod. Ask for it "
            "with -temperature inf."
        )
    ens = ensemble_mod.read(ensemble_path)
    probabilities = probabilities_mod.read(probabilities_path)
    if probabilities.kind != "canonical":
        raise Sod2cifError(
            f"{probabilities_path} was written by gcstatsod, but {level_dir} is "
            "a composition level. A grand-canonical average is run from the "
            "directory holding the INGC."
        )
    stale = probabilities_mod.check_fresh(probabilities_path, energies_path)
    if stale:
        warnings.append(stale)

    block = probabilities.at(temperature)
    tie = _tied_ground_state(block)
    if tie:
        warnings.append(tie)
    weights = {row.index: row.probability for row in block.rows}
    if len(weights) != len(ens.configurations):
        raise Sod2cifError(
            f"{probabilities_path} has {len(weights)} configurations at "
            f"{block.label} but {ensemble_path} has {len(ens.configurations)}. "
            "They are out of step; rerun sod_stat.sh."
        )
    missing = [config.index for config in ens.configurations if config.index not in weights]
    if missing:
        raise Sod2cifError(
            f"{probabilities_path} has no weight for configuration(s) "
            f"{missing[:5]}{'...' if len(missing) > 5 else ''}."
        )
    if probabilities.metropolis is not None:
        warnings.append(
            f"This is a Metropolis-sampled ensemble; statsod weighted it by "
            f"Omega/sum(Omega) at the sampling temperature "
            f"{probabilities.metropolis:g} K, so the average is at that "
            "temperature whatever block was asked for."
        )

    entries = [
        Contribution(positions=config.positions, weight=weights[config.index],
                     level=level_dir, index=config.index)
        for config in ens.configurations
    ]
    return WeightedEnsemble(
        entries=entries,
        kind="canonical",
        temperature=block.temperature,
        label=block.label,
        targets=ens.targets,
        levels=[level_dir.name],
        configurations=len(ens.configurations),
        sum_degeneracies=ens.sum_degeneracies(),
        ensemble_kind=ens.kind,
        warnings=warnings,
    )


def _grand_canonical_ensemble(x_dir: Path, root: Path, temperature,
                              warnings) -> WeightedEnsemble:
    """Every level in the INGC range, weighted by ``gcstatsod``.

    The composition is not fixed here.  ``gcstatsod``'s rows are indexed by
    ``(n, m)`` across the whole range, and the weights are already
    degeneracy-weighted representative probabilities in exactly the convention
    ``statsod`` uses -- so past this function nothing downstream can tell the
    two ensembles apart.

    **There is no degeneracy-only shortcut here**, and the asymmetry with the
    canonical case is physical rather than an omission.  Canonically the weights
    are ``Omega_m exp(-E_m / kT)``, so as T -> infinity the energies drop out
    and ``Omega_m / sum(Omega)`` is the whole answer.  Grand canonically they
    are ``Omega exp(-(E - mu n) / kT)``, and the ``mu n`` term does not
    disappear with the energies: at fixed ``mu`` it vanishes too and the limit
    is uniform over the range -- which means the composition is whatever the
    degeneracies say and ``mu`` has stopped mattering -- while at fixed ``x``,
    which is what every ``INGC`` in this repository asks for, holding x
    requires ``mu / kT`` to approach a constant, leaving
    ``Omega(n,m) * lambda^n`` with ``lambda`` solved so that ``<n> / N = x``.
    Energies are gone in both, but a one-parameter solve is not.

    On example04's ``x250`` the difference is not subtle: ``gcstatsod``'s
    infinite-temperature block gives x = 0.250000, as asked, and weighting by
    ``Omega`` alone over n00..n08 gives x = 0.500000.

    That solve stays in Fortran, by decision and not by accident: a root find is
    statistical mechanics, ``gcstatsod`` already does it, and a second
    implementation here would be a second thing to keep correct.  This function
    reads the block or refuses; it never solves for lambda.
    """
    probabilities_path = x_dir / "probabilities.dat"
    if not probabilities_path.is_file():
        raise Sod2cifError(
            f"{probabilities_path} not found. sod2cif reads the ensemble "
            "weights gcstatsod computed rather than recomputing them; run "
            "sod_gcstat.sh here first.\n"
            "       There is no shortcut here. The degeneracies alone give the "
            "canonical average at\n"
            "       infinite temperature, but not the grand-canonical one: at "
            "fixed x the T -> infinity\n"
            "       weights are Omega(n,m) * lambda^n with lambda solved to "
            "hold x, which is what\n"
            "       gcstatsod does. Weighting by Omega alone over the range "
            "would answer a different\n"
            "       question -- x = 0.5 rather than the x you asked for."
        )
    settings = ingc_mod.read(x_dir / "INGC")
    probabilities = probabilities_mod.read(probabilities_path)
    if probabilities.kind != "grand-canonical":
        raise Sod2cifError(
            f"{probabilities_path} was written by statsod, but {x_dir} holds an "
            "INGC. Run sod_gcstat.sh here."
        )
    block = probabilities.at(temperature)

    levels: dict[int, object] = {}
    names: list[str] = []
    newest_energies = None
    for level in settings.levels:
        directory = paths.level_dir_by_number(root, level)
        if directory is None or not (directory / "ENSEMBLE").is_file():
            raise Sod2cifError(
                f"the INGC covers levels {settings.nsubsmin} to "
                f"{settings.nsubsmax}, but level {level} has no ENSEMBLE under "
                f"{root}. gcstatsod needed every level in the range and so does "
                "this; run sod_comb.sh for the missing one."
            )
        levels[level] = ensemble_mod.read(directory / "ENSEMBLE")
        names.append(directory.name)
        energies = directory / "ENERGIES"
        if energies.is_file():
            if newest_energies is None or \
                    energies.stat().st_mtime > newest_energies.stat().st_mtime:
                newest_energies = energies
    if newest_energies is not None:
        stale = probabilities_mod.check_fresh(probabilities_path, newest_energies)
        if stale:
            warnings.append(stale)

    reference = levels[settings.nsubsmin]
    if len(reference.targets) != 1:
        raise Sod2cifError(
            f"{x_dir / 'INGC'} states one substitution range, so gcstatsod is "
            f"single-target, but the levels declare {len(reference.targets)} "
            "targets. A grand-canonical average over several targets is not "
            "something INGC can express."
        )
    symbols = reference.targets[0].substituents

    entries = []
    for row in block.rows:
        ens = levels.get(row.level)
        directory = paths.level_dir_by_number(root, row.level)
        if ens is None:
            raise Sod2cifError(
                f"{probabilities_path} carries level {row.level}, which the "
                f"INGC range {settings.nsubsmin}..{settings.nsubsmax} does not."
            )
        if not 1 <= row.index <= len(ens.configurations):
            raise Sod2cifError(
                f"{probabilities_path} carries configuration {row.index} of "
                f"level {row.level}, which has {len(ens.configurations)}."
            )
        config = ens.configurations[row.index - 1]
        if config.index != row.index:
            raise Sod2cifError(
                f"level {row.level}: ENSEMBLE row {row.index} is numbered "
                f"{config.index}; the file is not in configuration order."
            )
        if ens.targets[0].substituents != symbols:
            raise Sod2cifError(
                f"level {row.level} substitutes {ens.targets[0].substituents} "
                f"but level {settings.nsubsmin} substitutes {symbols}; the "
                "levels are not from one project."
            )
        entries.append(Contribution(
            positions=config.positions, weight=row.probability,
            level=directory, index=row.index,
        ))

    total_configurations = sum(len(ens.configurations) for ens in levels.values())
    return WeightedEnsemble(
        entries=entries,
        kind="grand-canonical",
        weights_from="gcstatsod",
        temperature=block.temperature,
        label=block.label,
        targets=reference.targets,
        levels=names,
        configurations=total_configurations,
        sum_degeneracies=sum(ens.sum_degeneracies() for ens in levels.values()),
        ensemble_kind=reference.kind,
        chemical_potential=block.chemical_potential,
        composition=block.composition,
        mean_level=block.mean_level(),
        warnings=warnings,
    )


# ── the geometry half ────────────────────────────────────────────────────────

def config_dirs_of(entries: list[Contribution]) -> dict[tuple[Path, int], Path]:
    """The ``cYY`` directory of every configuration, by (level, index).

    Found rather than spelled: the padding of ``cYY`` depends on how many
    configurations the level holds -- ``c1`` in example04, ``c01`` in
    example01's 71-configuration VASP level, ``c0001`` in example16's 8043 --
    so ``paths.config_dirs`` globs and parses the index, and this collects one
    mapping per level that takes part.
    """
    out: dict[tuple[Path, int], Path] = {}
    for level in dict.fromkeys(entry.level for entry in entries):
        for index, directory in paths.config_dirs(level):
            out[(level, index)] = directory
    return out


def geometry_filename(entries: list[Contribution], directories,
                      relaxed: str | None) -> str | None:
    """Which per-configuration file holds the relaxed geometry.

    Named by the caller, or the first of :data:`GEOMETRY_FILES` that the first
    configuration actually has.  None means this project has no relaxed
    geometry at all, which is not an error: most of SOD's examples are
    enumeration-only, and the occupancy average is what they can give.
    """
    if relaxed:
        return relaxed
    if not entries:
        return None
    first = directories.get((entries[0].level, entries[0].index))
    if first is None:
        return None
    for candidate in GEOMETRY_FILES:
        if (first / candidate).is_file():
            return candidate
    return None


def expected_symbols(parent: insod_mod.Insod, weighted: WeightedEnsemble,
                     contribution: Contribution, sites) -> list[str | None]:
    """The SOD species on every supercell site of one configuration.

    ``None`` where a vacancy leaves no atom at all, because ``genersod`` writes
    no atom there (``resolve_target_atom`` / ``site_vacancy`` in
    ``src/genersod.f90``) -- which is what shifts every later atom in the file
    and is why the correspondence is computed rather than assumed.

    An ``ENSEMBLE`` position is a 1-based supercell atom index, so site
    ``position - 1`` carries that substituent.  Checked against ``combsod``'s
    own numbering in ``tests/geometry.py``.
    """
    symbols: list[str | None] = [
        parent.symbols[species] for species in sites.species
    ]
    target_species = {parent.sptarget[t] - 1: t
                      for t in range(len(weighted.targets))}
    for index, species in enumerate(sites.species):
        target = target_species.get(species)
        if target is not None:
            symbols[index] = weighted.targets[target].remaining
    for column, (target, substituent) in enumerate(weighted.columns):
        label = weighted.targets[target].substituents[substituent]
        for position in contribution.positions[column]:
            symbols[position - 1] = label
    return [None if symbol is not None and _is_vacancy(symbol) else symbol
            for symbol in symbols]


def atom_sites(symbols, kind: str) -> list[int]:
    """The supercell site each atom of a structure file belongs to, in file order.

    ``genersod`` writes one atom per occupied site, and every relaxer in this
    repository preserves the order it read -- ``sod_mace_run.sh`` writes back
    the ``Atoms`` it was given, and a ``CONTCAR`` keeps its ``POSCAR``'s order.
    But the two writers do not agree on what that order *is*, so this cannot be
    a single rule:

    * ``sw_write_cif_p1`` walks the sites and writes one atom each, so a CIF is
      in **site order** (vacancies simply absent);
    * ``sw_write_poscar`` must group atoms by species, as the format requires,
      so a POSCAR is in **species blocks** -- the species in order of first
      appearance in site order, and within each block the sites ascending.

    Both are in ``src/structwriters.f90``, and the POSCAR block order depends on
    the configuration, since which species appears first depends on which site
    is substituted.  Deriving it from the configuration's own symbols reproduces
    that, and the per-atom species check in :func:`site_coordinates` then
    verifies the result against the file itself.
    """
    occupied = [index for index, symbol in enumerate(symbols) if symbol is not None]
    if kind != "vasp":
        return occupied
    order: list[str] = []
    for index in occupied:
        if symbols[index] not in order:
            order.append(symbols[index])
    return [index for species in order for index in occupied
            if symbols[index] == species]


def site_coordinates(structure: structures_mod.Fractional, symbols, kind: str,
                     source: str) -> list[tuple | None]:
    """Line the atoms of a structure file up with the supercell sites.

    The order is :func:`atom_sites`'s, and it is verified rather than trusted:
    every atom's species is checked against what the ``ENSEMBLE`` says sits on
    the site it was matched to.  A reader that sorted by element, expanded
    symmetry or dropped a site would line every displacement up with the wrong
    atom and produce a *plausible* structure, which is the one failure that
    cannot be noticed in the output.
    """
    occupied = atom_sites(symbols, kind)
    if len(structure) != len(occupied):
        raise Sod2cifError(
            f"{source} holds {len(structure)} atoms, but this configuration "
            f"occupies {len(occupied)} of the supercell's {len(symbols)} sites.\n"
            "       The file does not describe this configuration, or a reader "
            "has changed its atom list."
        )
    out: list[tuple | None] = [None] * len(symbols)
    for atom, site in enumerate(occupied):
        wanted = element_symbol(symbols[site])
        found = structure.symbols[atom] if atom < len(structure.symbols) else ""
        if found and found != wanted:
            raise Sod2cifError(
                f"{source}: atom {atom + 1} is {found}, but this configuration "
                f"puts {wanted} on supercell site {site + 1}.\n"
                "       The structure's atom order is not the one genersod "
                "wrote, so every displacement\n"
                "       would be attached to the wrong site."
            )
        out[site] = structure.coords[atom]
    return out


def average_geometry(weighted: WeightedEnsemble, parent: insod_mod.Insod,
                     operators: list, expansion, relaxed: str | None,
                     warnings: list[str]) -> geometry_mod.GeometryAverage:
    """Average the relaxed cells and coordinates of a weighted ensemble.

    Returns a :class:`pysod.geometry.GeometryAverage` whose ``case`` says how
    much could be averaged: ``parent`` when the configurations were never
    relaxed, ``coordinates`` when they were relaxed at fixed cell, and
    ``cell+coordinates`` when the cell relaxed too.  Which of the three it is
    comes from the structures themselves, not from a flag and not from the
    calculator's name.

    Coverage is all or nothing.  A relaxed structure for *some* configurations
    is refused rather than averaged over the subset, because the weights belong
    to the whole ensemble: leaving a configuration out does not leave a gap, it
    silently redistributes its weight over the others.
    """
    sites = geometry_mod.supercell_sites(expansion, operators, *parent.supercell)
    group = symmetry.supercell_operators(operators, *parent.supercell)
    directories = config_dirs_of(weighted.entries)
    name = geometry_filename(weighted.entries, directories, relaxed)
    if name is None:
        return geometry_mod.GeometryAverage(
            case="parent", configurations=len(weighted.entries),
            notes=[f"no relaxed geometry found: no cYY/ directory holds any of "
                   f"{', '.join(GEOMETRY_FILES)} -- occupancies averaged over "
                   "the parent's geometry"],
        )

    absent = [entry for entry in weighted.entries
              if (entry.level, entry.index) not in directories]
    if absent:
        shown = ", ".join(f"{entry.level.name}/c{entry.index}"
                          for entry in absent[:6])
        raise Sod2cifError(
            f"{len(absent)} of {len(weighted.entries)} configurations have no "
            f"cYY directory ({shown}{', ...' if len(absent) > 6 else ''}).\n"
            "       Run sod_gener.sh to write the configuration structures, or "
            "pass -geometry off to average\n"
            "       the occupancies alone."
        )

    paths_by_entry = [directories[(entry.level, entry.index)] / name
                      for entry in weighted.entries]
    missing = [path for path in paths_by_entry if not path.is_file()]
    if missing and len(missing) == len(paths_by_entry):
        return geometry_mod.GeometryAverage(
            case="parent", configurations=len(weighted.entries),
            notes=[f"no configuration has a {name}: occupancies averaged over "
                   "the parent's geometry"],
        )
    if missing:
        shown = ", ".join(str(path.parent.name) for path in missing[:6])
        raise Sod2cifError(
            f"{len(missing)} of {len(paths_by_entry)} configurations have no "
            f"{name} ({shown}{', ...' if len(missing) > 6 else ''}).\n"
            "       An average over the rest would hand their weight to the "
            "configurations that do have one,\n"
            "       which is a different ensemble. Relax the missing ones, or "
            "pass -geometry off to average\n"
            "       the occupancies alone."
        )

    try:
        kind = structures_mod.structure_format(name)
    except structures_mod.TrainLocalError as exc:
        raise Sod2cifError(str(exc)) from None

    averager = geometry_mod.Averager(sites, group, parent.coords,
                                    parent.supercell, parent.cell)
    for entry, path in zip(weighted.entries, paths_by_entry):
        source = f"{entry.level.name}/{path.parent.name}/{name}"    # nXX/cYY/file
        try:
            structure = structures_mod.read_fractional(path, context=source)
        except structures_mod.TrainLocalError as exc:
            raise Sod2cifError(str(exc)) from None
        symbols = expected_symbols(parent, weighted, entry, sites)
        coords = site_coordinates(structure, symbols, kind, source)
        averager.add(entry.weight, parameters=structure.cell, coords=coords)

    result = averager.result()
    if result.cell_deviation > 0.02:
        warnings.append(
            f"the averaged cell was {result.cell_deviation:.1%} away from one "
            f"the parent's symmetry accepts, before it was projected onto it. "
            "The relaxations have left the parent's lattice type, so the "
            "average structure's cell is a projection of something the "
            "ensemble does not really have."
        )
    return result


def average(directory: Path | str, temperature: float | None = None,
            project_root: Path | str | None = None, *,
            geometry: bool = True, relaxed: str | None = None) -> Average:
    """Average one directory at one temperature.

    *directory* is either an ``nXX`` composition level, giving the canonical
    ensemble at fixed composition, or a directory holding an ``INGC``, giving
    the grand-canonical ensemble at fixed chemical potential.  Those are the
    only two places an ensemble is defined, and :func:`detect_mode` decides
    which by what is in the directory.

    *temperature* is matched against the blocks the Fortran side wrote, and
    nothing is interpolated.  It **defaults to the infinite-temperature limit**
    (``None``), which is the one average that is defined by the enumeration
    alone: energies drop out as T -> infinity, leaving each configuration
    weighted by its degeneracy.  So it is available before any calculator has
    run, and asking for it needs no argument.

    *geometry* averages the relaxed cells and coordinates as well, when the
    configurations have been relaxed, and is on by default: see
    :func:`average_geometry` for the three cases it distinguishes and how it
    tells them apart.  ``geometry=False`` gives the occupancies over the
    parent's geometry, which is all this tool did before.  *relaxed* names the
    per-configuration structure file, for the case where the default order --
    ``relaxed.cif``, ``relaxed_POSCAR``, ``CONTCAR`` -- picks the wrong one.
    """
    directory = Path(directory)
    root = Path(project_root) if project_root is not None else directory.parent
    # float("inf") and None mean the same thing here, because both spellings
    # turn up: pysod.thermo indexes its rows by math.inf, YAML writes .inf, and
    # the command line takes the word. Nothing downstream should have to care.
    if temperature is not None and math.isinf(float(temperature)):
        temperature = None

    mode = detect_mode(directory)
    for path, hint in (
        (root / "INSOD", "every SOD project has one"),
        (root / "SGO", "every SOD project has one"),
        (root / "EQMATRIX", "run sod_comb.sh to write it"),
    ):
        if not path.is_file():
            raise Sod2cifError(f"{path} not found; {hint}.")

    parent = insod_mod.read(root / "INSOD")
    operators = symmetry.read_sgo(root / "SGO")
    spacegroup_title = (root / "SGO").read_text().splitlines()[0].strip()
    blocks = eqmatrix.read(root / "EQMATRIX")

    warnings: list[str] = []
    if mode == "canonical":
        weighted = _canonical_ensemble(directory, temperature, warnings)
    else:
        weighted = _grand_canonical_ensemble(directory, root, temperature, warnings)

    if len(blocks) != len(parent.sptarget):
        raise Sod2cifError(
            f"{root / 'EQMATRIX'} holds {len(blocks)} target blocks but "
            f"{root / 'INSOD'} declares {len(parent.sptarget)} targets."
        )
    if len(weighted.targets) != len(parent.sptarget):
        raise Sod2cifError(
            f"the ensemble describes {len(weighted.targets)} targets but "
            f"{root / 'INSOD'} declares {len(parent.sptarget)}."
        )
    for target_index, labels in enumerate(parent.newsymbols):
        for label in labels[:-1]:
            if _is_molecule(label):
                raise Sod2cifError(
                    f"target {target_index + 1} substitutes the molecule {label}. "
                    "An average structure over molecular orientations is not "
                    "something sod2cif version 1 can express: the molecule is "
                    "placed with a random orientation at each site, so its atoms "
                    "have no common crystallographic position to average onto."
                )

    species_of = _species_of_atoms(parent)
    expansion = symmetry.expand(parent.coords, species_of, operators, *parent.supercell)
    attribution = build_orbits(parent, blocks, expansion)
    offsets = eqmatrix.offsets(expansion.counts_supercell, parent.sptarget)

    # accumulator[target][orbit][substituent] = thermally averaged occupancy
    accumulator = [
        [[0.0] * len(weighted.targets[t].substituents) for _ in attribution[t]]
        for t in range(len(blocks))
    ]
    columns = weighted.columns
    for contribution in weighted.entries:
        weight = contribution.weight
        if weight == 0.0:
            continue
        for column, (target, substituent) in enumerate(columns):
            local = {position - offsets[target]
                     for position in contribution.positions[column]}
            for orbit_index, (orbit, _) in enumerate(attribution[target]):
                members = set(orbit)
                hits = len(local & members)
                if hits:
                    accumulator[target][orbit_index][substituent] += \
                        weight * hits / len(members)

    orbits: list[OrbitAverage] = []
    for target, entries in enumerate(attribution):
        target_info = weighted.targets[target]
        parent_species = parent.symbols[parent.sptarget[target] - 1]
        for orbit_index, (orbit, parent_atom) in enumerate(entries):
            occupancies = {
                symbol: accumulator[target][orbit_index][j]
                for j, symbol in enumerate(target_info.substituents)
            }
            total = sum(occupancies.values())
            if total > 1.0 + OCCUPANCY_TOLERANCE:
                raise Sod2cifError(
                    f"target {target + 1}, orbit {orbit_index + 1}: substituent "
                    f"occupancies sum to {total:.8f}, which is more than one site."
                )
            orbits.append(
                OrbitAverage(
                    target=target,
                    orbit=orbit_index,
                    sites=len(orbit),
                    parent_atom=parent_atom,
                    parent_symbol=parent_species,
                    occupancies=occupancies,
                    remaining=target_info.remaining,
                    remaining_occupancy=1.0 - total,
                )
            )

    geometry_result = None
    if geometry:
        geometry_result = average_geometry(
            weighted, parent, operators, expansion, relaxed, warnings)

    diagnostics = _validate(weighted, orbits, warnings)
    diagnostics["temperature"] = weighted.label
    diagnostics["ensemble"] = weighted.ensemble_kind
    diagnostics["mode"] = weighted.kind
    if geometry_result is not None:
        diagnostics["geometry"] = geometry_result.case

    return Average(
        temperature=weighted.temperature,
        orbits=orbits,
        parent=parent,
        operators=operators,
        spacegroup_title=spacegroup_title,
        configurations=weighted.configurations,
        sum_degeneracies=weighted.sum_degeneracies,
        ensemble_kind=weighted.ensemble_kind,
        level=directory.name,
        mode=weighted.kind,
        levels=weighted.levels,
        chemical_potential=weighted.chemical_potential,
        composition=weighted.composition,
        mean_level=weighted.mean_level,
        weights_from=weighted.weights_from,
        geometry=geometry_result,
        warnings=warnings,
        diagnostics=diagnostics,
    )


def _tied_ground_state(block) -> str | None:
    """Notice a tied minimum whose weight went to one representative.

    At T=0 older versions of ``statsod`` put the whole probability on the first configuration at
    the minimum energy.  When several are tied, the T->0 limit of the Boltzmann
    average instead shares the weight between them in proportion to their
    degeneracies, so the two disagree -- and the structure that comes out is the
    ground state of one representative rather than of the manifold.

    sod2cif uses the weights statsod computed and does not second-guess them, so
    this says so rather than quietly producing a different answer than the file
    it was given.  Relevant only where a tie exists; silent otherwise.
    """
    if not block.rows:
        return None
    minimum = min(row.energy for row in block.rows)
    tied = [row for row in block.rows if abs(row.energy - minimum) <= DEGENERATE_ENERGY]
    if len(tied) < 2:
        return None
    carrying = [row for row in tied if row.probability > 0.0]
    if len(carrying) == len(tied):
        return None
    total = sum(row.degeneracy for row in tied)
    shares = ", ".join(
        f"{row.index} ({row.degeneracy}/{total})" for row in tied
    )
    return (
        f"at {block.label}, {len(tied)} configurations share the minimum energy "
        f"but statsod gave the whole weight to "
        f"{', '.join(str(row.index) for row in carrying)}. The T->0 limit of the "
        f"Boltzmann average would instead split it by degeneracy: {shares}. "
        "This average follows probabilities.dat; treat the T=0 structure of a "
        "tied ground state with care."
    )


def _validate(weighted: WeightedEnsemble, orbits, warnings) -> dict:
    """Occupancy normalisation and composition, before anything is written.

    The composition check means different things in the two ensembles, and the
    grand-canonical one is the stronger.  Canonically it confirms that the
    averaged occupancies reproduce the substituent count the level was
    enumerated at -- a number from the INSOD, so an internal consistency check.
    Grand canonically the count is not fixed; the check is against <n> from the
    weights, and then against the composition gcstatsod printed in its own
    header, which is a second computation rather than the same one twice.
    """
    diagnostics: dict = {}

    worst_norm = max(
        (abs(entry.substituted + entry.remaining_occupancy - 1.0) for entry in orbits),
        default=0.0,
    )
    if worst_norm > OCCUPANCY_TOLERANCE:
        raise Sod2cifError(
            f"site occupancies are off normalisation by {worst_norm:.2e}; "
            "the orbit average did not conserve site count."
        )
    diagnostics["occupancy_error"] = worst_norm

    details = []
    worst = 0.0
    for target, target_info in enumerate(weighted.targets):
        for j, symbol in enumerate(target_info.substituents):
            counted = sum(
                entry.occupancies[symbol] * entry.sites
                for entry in orbits if entry.target == target
            )
            if weighted.kind == "canonical":
                expected = float(target_info.counts[j])
            else:
                expected = weighted.mean_level
                if expected is None:
                    continue
            worst = max(worst, abs(counted - expected))
            details.append((symbol, counted, expected))
    if worst > COMPOSITION_TOLERANCE:
        lines = "; ".join(
            f"{symbol}: {counted:.6f} vs {expected:.6f}"
            for symbol, counted, expected in details
        )
        raise Sod2cifError(
            f"the averaged occupancies do not reproduce the ensemble composition "
            f"({lines}). The orbit attribution or the weights are wrong; nothing "
            "was written."
        )
    diagnostics["composition_error"] = worst
    diagnostics["composition"] = details

    # Grand canonically, gcstatsod printed its own <x>.  Comparing it with what
    # the weights give is a cross-check between two computations.
    if weighted.kind == "grand-canonical" and weighted.composition is not None:
        sites = sum(entry.sites for entry in orbits)
        if sites:
            derived = sum(
                entry.occupancies[symbol] * entry.sites
                for entry in orbits for symbol in entry.occupancies
            ) / sites
            gap = abs(derived - weighted.composition)
            diagnostics["composition_vs_gcstatsod"] = gap
            if gap > GRAND_CANONICAL_X_TOLERANCE:
                warnings.append(
                    f"the averaged occupancies give x = {derived:.9f} but "
                    f"gcstatsod's header says {weighted.composition:.9f} "
                    f"(difference {gap:.2e}). These are two separate "
                    "computations of the same quantity and should agree."
                )
    return diagnostics


def _geometry_summary(geometry_result: geometry_mod.GeometryAverage) -> str:
    """One line saying what was averaged, for the CIF header and the terminal."""
    if geometry_result.case == "parent":
        return "parent's, not averaged (the configurations were not relaxed)"
    total = len(geometry_result.sites)
    free = sum(1 for entry in geometry_result.sites if entry.freedom)
    moved = sum(1 for entry in geometry_result.sites if entry.moved)
    if free == 0:
        detail = (f"all {total} site(s) symmetry-fixed, so none moved"
                  if total else "no sites")
    else:
        detail = f"{moved} of the {free} site(s) free to move did"
    what = ("cell and coordinates averaged" if geometry_result.case == "cell+coordinates"
            else "coordinates averaged, cell fixed in the relaxations")
    return f"{what}; {detail}"


def to_structure(result: Average, name: str = "average",
                 cutoff: float = 0.0) -> cifwrite.Structure:
    """The average as something :mod:`pysod.cifwrite` can write.

    The asymmetric unit is the one the INSOD states and the operators are the
    SGO's, which is what keeps the output in the parent setting rather than in
    whatever symmetry a symmetry finder would make of the result.

    The cell and the coordinates are the *averaged* ones when the ensemble was
    relaxed and :func:`average_geometry` could form them, and the parent's
    otherwise -- which is the only thing available for an enumeration-only
    project, and what this tool wrote for every project before geometry
    averaging existed.  ``result.geometry.case`` says which, and the CIF says
    so in a comment: a file that does not state whether its cell was measured
    or assumed is a file that will be misread.
    """
    parent = result.parent
    species_of = _species_of_atoms(parent)
    by_atom = {entry.parent_atom: entry for entry in result.orbits}
    geometry_result = result.geometry
    cell = parent.cell
    displacements: dict[int, tuple] = {}
    if geometry_result is not None:
        if geometry_result.cell is not None:
            cell = tuple(geometry_result.cell)
        displacements = {
            entry.parent_atom: entry.displacement
            for entry in geometry_result.sites
        }

    def position(atom: int, coord) -> tuple:
        shift = displacements.get(atom)
        if shift is None:
            return tuple(coord)
        return tuple(coord[k] + shift[k] for k in range(3))

    spread = {}
    if geometry_result is not None:
        for entry in geometry_result.sites:
            # One tensor per *site*, not per species: the average is one-body
            # in geometry as well as in occupancy, so what is known is the
            # spread of positions at that site over the ensemble, not how it
            # divides between the species sharing it. Every row of a mixed site
            # therefore carries the same value, which is the honest reading of
            # what was computed.
            u_iso = geometry_mod.isotropic_u(entry.covariance, cell)
            aniso = (None if geometry_mod.is_isotropic(entry.covariance, cell)
                     else geometry_mod.cif_u_tensor(entry.covariance, cell))
            spread[entry.parent_atom] = (u_iso, aniso)

    def parameters_for(atom: int):
        return spread.get(atom, (None, None))

    counters: dict[str, int] = {}

    def label_for(symbol: str) -> str:
        counters[symbol] = counters.get(symbol, 0) + 1
        return f"{symbol}{counters[symbol]}"

    sites: list[cifwrite.Site] = []
    for atom, parent_coord in enumerate(parent.coords):
        coord = position(atom, parent_coord)
        symbol = parent.symbols[species_of[atom]]
        u_iso, u_aniso = parameters_for(atom)
        entry = by_atom.get(atom)
        if entry is None:
            sites.append(cifwrite.Site(label_for(symbol), symbol, *coord,
                                       occupancy=1.0, u_iso=u_iso,
                                       u_aniso=u_aniso))
            continue
        # A mixed site: one row per species sharing the coordinate.  A vacancy
        # gets no row at all -- it is the absence of one -- so the rows on such
        # a site deliberately sum to less than 1.
        for substituent, occupancy in entry.occupancies.items():
            if _is_vacancy(substituent) or occupancy < cutoff:
                continue
            element = element_symbol(substituent)
            sites.append(
                cifwrite.Site(label_for(element), element, *coord,
                              occupancy=occupancy, u_iso=u_iso, u_aniso=u_aniso)
            )
        element = element_symbol(entry.remaining)
        if entry.remaining_occupancy >= cutoff:
            sites.append(
                cifwrite.Site(label_for(element), element, *coord,
                              occupancy=entry.remaining_occupancy,
                              u_iso=u_iso, u_aniso=u_aniso)
            )

    number = None
    for token in result.spacegroup_title.replace("(", " ").split():
        if token.isdigit():
            number = int(token)
            break

    comments = [
        "Ensemble-average structure written by sod2cif.",
        "",
        f"Ensemble            {result.mode}",
        f"Directory           {result.level}",
        f"Temperature         {result.label}",
        f"Configurations      {result.configurations} inequivalent "
        f"({result.ensemble_kind}), {result.sum_degeneracies} in the full space",
        f"Parent symmetry     {result.spacegroup_title}",
        f"Weights             {'degeneracies (T -> infinity)' if result.weights_from == 'degeneracies' else result.weights_from}",
    ]
    extra = [
        ("_sod2cif_ensemble", result.mode),
        ("_sod2cif_temperature", result.label),
        ("_sod2cif_directory", result.level),
        ("_sod2cif_configurations", str(result.configurations)),
        ("_sod2cif_weights", result.weights_from),
        ("_sod2cif_full_configurations", str(result.sum_degeneracies)),
    ]
    if result.mode == "grand-canonical":
        comments.append(f"Levels              {', '.join(result.levels)}")
        if result.chemical_potential is not None:
            comments.append(f"Chemical potential  {result.chemical_potential:.8f} eV")
            extra.append(("_sod2cif_chemical_potential",
                          f"{result.chemical_potential:.8f}"))
        if result.composition is not None:
            comments.append(f"Composition x       {result.composition:.8f}")
            extra.append(("_sod2cif_composition", f"{result.composition:.8f}"))
        if result.mean_level is not None:
            comments.append(f"Mean substituents   {result.mean_level:.8f}")
        extra.append(("_sod2cif_levels", " ".join(result.levels)))
    if geometry_result is not None:
        comments.append(
            f"Geometry            {_geometry_summary(geometry_result)}")
        extra.append(("_sod2cif_geometry", geometry_result.case))
    if spread:
        comments += [
            "",
            "The displacement parameters are STATIC disorder, not thermal",
            "motion: the spread of positions the ensemble's configurations put",
            "each site in, about the average above. No CIF tag distinguishes",
            "the two, so a refinement will absorb them into its own ADPs --",
            "which is the comparison they are for. One tensor per site, not",
            "per species: the average is one-body in geometry as in occupancy.",
        ]
    comments += [
        "",
        "Occupancies are the one-body thermal average over the full",
        "configurational space.",
    ]
    if geometry_result is None or geometry_result.case == "parent":
        comments.append("Coordinates and cell are the parent's, not averaged.")
    else:
        comments += [
            "Cell and coordinates are averaged over the same ensemble and",
            "projected onto the parent's symmetry, so a site whose symmetry",
            "forbids a displacement carries none however its configurations",
            "relaxed. See docs/sod2cif.rst.",
        ]
    comments.append("This structure does not encode short-range order.")

    return cifwrite.Structure(
        cell=cell,
        sites=sites,
        operators=result.operators,
        name=name,
        spacegroup_name=None,
        spacegroup_number=number,
        comments=comments,
        extra=extra,
    )


def write(result: Average, path: Path | str, name: str = "average",
          cutoff: float = 0.0) -> None:
    """Write the average structure as a CIF.

    *cutoff* omits atom-site rows below that occupancy.  Normalisation and
    composition were checked in :func:`average`, before anything could be
    omitted, so a cutoff can only make the written file incomplete -- never
    make an incorrect one look complete.
    """
    cifwrite.write(path, to_structure(result, name=name, cutoff=cutoff))
