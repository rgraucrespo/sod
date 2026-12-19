# SOD 0.93 - Notes for users

SOD (standing for Site-Occupancy Disorder) is a package of tools for the computer modelling of periodic systems with site disorder, using the supercell ensemble method. 

**📖 Full documentation: [sod.readthedocs.io](https://sod.readthedocs.io/en/latest/)** — installation, input/output formats, worked examples, Monte Carlo with CPME or CE, and MACE workflows.

The package is distributed under the [GPL licence](https://github.com/rgraucrespo/sod/blob/master/LICENSE.md). 

You can find below the essential info needed to use SOD. Please note that SOD authors can give only limited support to users.

## Contents

- [Quick start](#quick-start)
- [Functionalities](#functionalities)
- [Compiling and installing SOD](#compiling-and-installing-sod)
- [Regression tests](#regression-tests)
- [Content of the folders](#content-of-the-folders)
- [Running SOD](#running-sod)
  - [Setting up a project](#setting-up-a-project)
  - [Substitution counts (nsubs)](#substitution-counts-nsubs)
  - [Molecules (@NAME) and vacancies (%NAME)](#molecules-name-and-vacancies-name)
  - [The SGO file](#the-sgo-file)
  - [Starting from a CIF: sod_cif2sod.sh](#starting-from-a-cif-sod_cif2sodsh)
  - [Choosing the calculator: FILER](#choosing-the-calculator-filer)
  - [Template file philosophy](#template-file-philosophy)
  - [Calculator-specific notes](#calculator-specific-notes)
  - [Running the combinatorics: sod_comb.sh](#running-the-combinatorics-sod_combsh)
  - [Output of sod_comb.sh](#output-of-sod_combsh)
  - [Running the calculations: job_sender](#running-the-calculations-job_sender)
- [Directory structure and script calling levels](#directory-structure-and-script-calling-levels)
- [MACE machine-learning potential energies](#mace-machine-learning-potential-energies)
- [Choosing which configurations to calculate](#choosing-which-configurations-to-calculate)
- [Fine-tuning MACE on your own DFT](#fine-tuning-mace-on-your-own-dft)
- [Per-atom properties from sparse DFT labels](#per-atom-properties-from-sparse-dft-labels)
- [NMR chemical shifts from VASP](#nmr-chemical-shifts-from-vasp)
- [Configurational averages and thermodynamics](#configurational-averages-and-thermodynamics)
- [Grand-canonical analysis](#grand-canonical-analysis)
- [Averaging spectra](#averaging-spectra)
- [The average structure: sod_sod2cif.sh](#the-average-structure-sod_sod2cifsh)
- [Special Quasirandom Structures (SQS) and Generalized Quasirandom Structures (GQS)](#special-quasirandom-structures-sqs-and-generalized-quasirandom-structures-gqs)
  - [Concept](#concept)
  - [Ensemble source: enumeration or random sampling](#ensemble-source-enumeration-or-random-sampling)
  - [Input file: INSQS](#input-file-insqs)
  - [Running SQS](#running-sqs)
  - [Output file: OUTSQS](#output-file-outsqs)
  - [Running GQS (thermal averaging)](#running-gqs-thermal-averaging)
  - [Output file: wc_parameters.dat](#output-file-wc_parametersdat)
  - [Example: example16](#example-example16)
  - [Selecting a SQS](#selecting-a-sqs)
- [Monte Carlo (MC)](#monte-carlo-mc)
  - [Choosing a Hamiltonian](#choosing-a-hamiltonian)
  - [Constrained Periodic Motif Expansion (CPME)](#constrained-periodic-motif-expansion-cpme)
    - [CPME Workflow](#cpme-workflow)
    - [cpme.model Format](#cpmemodel-format)
    - [CPME Monte Carlo workflow](#cpme-monte-carlo-workflow)
    - [Example: example15](#example-example15)
  - [Cluster Expansion (CE)](#cluster-expansion-ce)
    - [Fitting a binary cluster expansion](#fitting-a-binary-cluster-expansion)
    - [CE Monte Carlo workflow](#ce-monte-carlo-workflow)
    - [Integrating CE Monte Carlo free energies](#integrating-ce-monte-carlo-free-energies)
    - [Canonical CE heat-capacity peaks by cell size](#canonical-ce-heat-capacity-peaks-by-cell-size)
  - [Observables for CPME and CE](#observables-for-cpme-and-ce)
- [Examples](#examples)
- [Citing SOD](#citing-sod)


## Quick start

From the top of the unpacked SOD source tree, build SOD and run the example
in a temporary project. It uses the bundled energies and requires only the
compiled SOD tools.

```bash
(
    set -e
    make all
    sod_source=$PWD
    export PATH="$sod_source/bin:$PATH"
    sod_demo=$(mktemp -d)
    sod_example="$sod_source/examples/example01/FILER0_mace"
    cp "$sod_example/INSOD" "$sod_example/SGO" "$sod_demo/"
    cd "$sod_demo"
    sod_comb.sh
    cmp n04/ENSEMBLE "$sod_example/n04/ENSEMBLE"
    cp "$sod_example/n04/ENERGIES" n04/
    cd n04
    sod_stat.sh
    cat thermodynamics.dat
    printf 'Results in %s\n' "$PWD"
)
```

SOD writes 71 inequivalent configurations representing 35,960 arrangements.
The comparison checks that the configuration indices match the bundled energy
table before you copy it. The calculation writes `probabilities.dat` and
`thermodynamics.dat` in `n04/`. The final line prints the results directory.

Use `--help` with the core SOD commands to see where to run them and which
files they read and write.

- To start with your own structure, see [Starting from a CIF](#starting-from-a-cif-sod_cif2sodsh).
- To compute new energies, see [Choosing the calculator](#choosing-the-calculator-filer).
- For a system too large to enumerate, see [Enumeration or random sampling](#ensemble-source-enumeration-or-random-sampling).

## Functionalities

- Identification of all inequivalent configurations of site substitutions in an arbitrary supercell of an  initial target structure with any space group symmetry.
- Calculation of the degeneracies of configurations.
- Generation of input files for GULP, LAMMPS, VASP, CASTEP and Quantum ESPRESSO, or of plain CIF files for any code that reads them.
- Direct evaluation of configuration energies with the MACE machine-learning interatomic potential, including fixed-cell and variable-cell relaxation, without leaving SOD. See [pysod/README.md](pysod/README.md).
- Statistical mechanics processing of output using either canonical or grand-canonical ensembles.
- Construction of an effective configurational Hamiltonian by Constrained Periodic Motif Expansion (CPME), fitted from reference energies at low and/or high substitution levels, to predict the energies of configurations at intermediate compositions where full enumeration is intractable.
- Fitting a binary cluster expansion (CE) from configuration energies.
- Metropolis Monte Carlo (MC) sampling with either the CPME or CE Hamiltonian, with thermodynamic integration to obtain free energies.
- Uniform random sampling of the configurational space, an energy-free way to build large configuration sets for levels too big to enumerate.
- Special Quasirandom Structures (SQS) and Generalized Quasirandom Structures (GQS): identification of configurations with optimal short-range order and thermal averaging of pair correlations.

## Compiling and installing SOD

SOD is built from two layers. The enumeration, sampling and statistical-mechanics
programs are compiled from Fortran source with `make`, and that is all most
workflows need. The `pysod` Python layer adds project setup from a CIF,
calculator output readers and the MACE machine-learning tools; it is optional and
installed separately, and nothing in the compiled side depends on it. Both layers
are driven the same way, through the `bin/sod_*.sh` scripts, so which one a given
tool belongs to does not change how you run it. For the Python layer see
[pysod/README.md](pysod/README.md).

- Download the file sod(version).tar.gz (e.g. sod0.93.tar.gz) and copy to a directory, say ROOTSOD:
 
```bash
tar xzvf sod(version).tar.gz
```

- Make compile all the executables into the **bin** folder:
 
```bash 
make all
```

The default build uses `-O2`. Use `make DEBUG=1` for runtime checks and debug symbols.

- Add ROOTSOD/sod(version)/bin to your executables path 

```bash 
# add the bin folder to the executables path in your .bashrc file
export PATH=$PATH:ROOTSOD/sod(version)/bin
```

When running from the source tree, the Python wrappers find `pysod` beside
themselves. CIF import and other standard-library workflows need only Python 3.
The MACE tools also need the optional dependencies listed in
[pysod/README.md](pysod/README.md).

- Optionally, install system-wide, and then optionally add the Python layer:

```bash
make && sudo make install                   # programs and wrappers into PREFIX
$SOD_PYTHON -m pip install ".[mace]"        # the Python layer, optional
```

In that order. pip cannot express a dependency on the compiled programs, so
`pip install pysod` on its own gives a library that reads and writes SOD's files
but cannot enumerate or sample anything; `pysod.run` says so rather than failing
obscurely. Use `$SOD_PYTHON -m pip` rather than a bare `pip` — installing into a
different interpreter from the one the wrappers use is the likeliest way to end
up with a package that is installed and never found. `make install-python` runs
exactly that command and is never part of `make install`, which deliberately
does not copy `pysod/` anywhere: one source of truth beats a copy that drifts.

## Regression tests

After compiling, you can verify the build against committed reference outputs:

```bash
make test
# or equivalently:
./bin/sod_run_tests.sh
```

This runs 76 tests covering the full toolchain — `combsod`, `genersod`, `statsod`,
`cpmesod`, `randomsod`, `mcsod`, `mcstatsod`, `gcstatsod`, `sqssod`, and `gqssod` — each in an
isolated temporary directory, so committed reference files are never overwritten.
All tests should pass (`76 passed, 0 failed, 0 skipped`). The suite is
self-contained: CPME/MC outputs are regenerated on demand and compared against the
references committed under `examples/*/cpme_test_ref/` (or the relevant `nXX/`
folder). It also includes a physics cross-check confirming that Monte Carlo plus
thermodynamic integration (`mcstatsod`) reproduces the exact free energy of the
full configurational enumeration (`statsod`) on the same CPME Hamiltonian.

## Content of the folders

- sod(version)/src contains the source files.
- sod(version)/sgo is a library of space group operators (e.g. 131.sgo contains the operators of the space group 131).
- sod(version)/bin contains the executables. Compile for your platform using `make all`.
- sod(version)/pysod contains the Python layer: project setup from a CIF, calculator output readers, and the MACE machine-learning tools. It is optional — nothing in the compiled programs or the shell wrappers depends on it; see [pysod/README.md](pysod/README.md).
- sod(version)/examples contains twenty-one examples, covering a range of structure types, substitution modes (binary, multi-nary, multi-target, multi-target multi-nary, vacancies, molecules, parent molecules), and post-processing workflows (SQS/GQS, CPME/MC).

## Running SOD

### Setting up a project

- We recommend creating a new folder for each SOD project (a family of compositions within a given supercell). This top-level working directory is called SODPROJECT throughout this documentation. 

- In SODPROJECT, you must create a file named *INSOD* which contains all the information for running the combinatorics part of the program. Use the *INSOD* file given in one of the examples as a template. The file is self-explanatory. The format of this file is rigid, so keep the same number of blank lines.

### Substitution counts (nsubs)

- The `nsubs` field in INSOD controls how many atoms of each new species are placed at the target site(s). Several formats are supported:
  - **Fixed count** (e.g. `4`): enumerate configurations with exactly 4 substitutions. The endpoints are allowed: `0` gives the single parent (unsubstituted) configuration, and a count equal to the number of target sites gives the single fully-substituted configuration.
  - **Range** (e.g. `1:8`): SOD loops over all integer values from 1 to 8 in sequence, creating one `nXX/` folder per concentration. The range may start at `0` (e.g. `0:16` spans the parent through full substitution). Only valid when a single target site and a single new species are specified.
  - **Multi-nary** (e.g. `1 2` or `2 2 2`): place the specified numbers of each new species simultaneously on a single target site. The INSOD format supports up to 5 new species per target (senary disorder including the parent, e.g. `nsubs: 6 5 5 5 5` for a CoCrFeMnCu-on-Ni high-entropy alloy). **`combsod` full enumeration is limited to 3 new species per target** (quaternary disorder) — its combinatorial ranking algorithm does not generalize further, and full enumeration is combinatorially infeasible for quinary/senary compositions anyway. For 4+ new species, use `randomsod` (uniform random sampling) + `sqssod` (SQS scoring) instead; see example19. `randomsod`, `sqssod`, and `genersod` all support the full 5-species-per-target range.
  - **Multi-target** (e.g. two lines `2` then `1`): one line per target site, in the order listed in `sptarget`. The example places 2 substitutions on the first target site and 1 on the second, enumerating all joint configurations simultaneously under the full crystal symmetry.
  - **Multi-target multi-nary** (e.g. line 1: `1 1`, line 2: `1`): combines multi-target and multi-nary — each target site can independently have multiple new species. Each line contains space-separated counts for the new species on that site, and enumerates all joint configurations simultaneously.

### Molecules (@NAME) and vacancies (%NAME)

Two special prefixes extend the `newsymbol` field in INSOD beyond simple atomic substitution:

- **`@NAME`** — molecule: SOD reads `NAME.xyz` from the working directory (standard XYZ format: natoms, comment, then symbol x y z per line in Ångström), computes the centre of mass, and places the molecule at the substituted site with a uniformly random orientation. Each site gets an independent rotation. All output formats (CIF, GULP, VASP, CASTEP, QE, LAMMPS) expand the molecule into its individual atoms.

- **`%Symbol`** — vacancy: the atom at the substituted site is simply omitted from all output files. `Symbol` is informational only (e.g. `%Fe` or `%FeB`). 

Molecules and vacancies may appear in any `newsymbol` slot of any target site — including the remaining-species slot, and in multi-nary and multi-target substitutions — and up to 10 distinct molecule types can be used at once. The `newsymbol` field accepts up to 5 characters (prefix + 4-character name), e.g. `@MA`, `@FA`, `@CO2`, `%FeB`.

#### Parent-structure molecules

A molecule can also be part of the **parent structure**, rather than only being substituted in. This is useful when a molecular group is dynamically isotropic (a free rotor): the parent is represented by a single spherical placeholder species — a point that obeys the `SGO` site symmetry and the inequivalent-configuration enumeration — and the molecule is materialised only when `genersod` writes the explicit calculation inputs.

To use this, write the parent species in the `symbol` list with an **`@NAME`** prefix — the same `@NAME` convention used for substituted molecules. For example, to make every A-site of the parent a methylammonium molecule (`MA.xyz`):

```
# symbol(1:nsp): Atom symbols
@MA Pb I
```

SOD strips the `@`, treats the site as an ordinary spherical placeholder species `MA` for the symmetry analysis and enumeration, and records `MA.xyz` as the molecule to materialise. The placeholder must **not** also be a substitution target (a site cannot be both a disorder target and a parent molecule). At write time `genersod` expands each placeholder site into the molecule's atoms with an independent random orientation (as for substituted molecules), in all output formats (CIF, GULP, VASP, CASTEP, QE, LAMMPS). `combsod` sees a plain species symbol (`MA`) — the symmetry analysis is performed on the spherical placeholder.

> Note: parent molecules are expanded by `genersod` only. The `cpmesod`/`mcsod` energy-model programs read the `@NAME` symbol as a plain placeholder species and do not materialise parent molecules.

### The SGO file

- In SODPROJECT, you must also include a file named SGO with the matrix-vector representations of the symmetry operators. First check if your space group is included in the ROOTSOD/sod(version)/sgo library; if this is the case, just copy the file into your working directory, under the name SGO:

```bash
cp ROOTSOD/sod(version)/sgo/225.sgo ./SGO
```

otherwise you have to create the file using the International Tables of Crystallography, or from the website of the Bilbao Crystallographic Server <www.cryst.ehy.es>. The first three numbers in each line are one row of the operator matrix and the fourth number is the component of the operator translation vector.

### Starting from a CIF: sod_cif2sod.sh

If you already have a CIF describing the disordered structure — two atom sites
sharing one position with fractional occupancies, or a single site with
occupancy below one — `sod_cif2sod.sh` writes the `INSOD` and `SGO` for it, in a
supercell you choose:

```bash
sod_cif2sod.sh disordered.cif -supercell 2 2 2
sod_comb.sh
```

It writes those two files and stops, so you can read what it inferred before
spending anything. Options:

| Option | Meaning |
|---|---|
| `-supercell NA NB NC` | Supercell multipliers along **a**, **b**, **c** (required). |
| `-out DIR` | Where to write `INSOD` and `SGO` (default: the current directory). |
| `-primitive` | Reduce a centred cell to its primitive cell first, so `-supercell` multiplies the primitive cell. |
| `-range` | Write `nsubs` as `0:N` instead of `N`, so `sod_comb.sh` enumerates every level up to the target. |
| `-substitute SYMBOL` | Which occupant is the substituted species: an element symbol, or `vacancy`. Default: the minority occupant — for a partially occupied site, the vacancies when it is mostly occupied and the atoms when it is mostly vacant. |
| `-nearestx` | Accept the nearest composition the supercell can express, instead of stopping. |
| `-filer N` | FILER value to write (default: `-1`, enumeration only). |
| `-title TEXT` | Title line for the `INSOD`. |
| `-sgo FILE` | Use this operator file instead of the CIF's own symmetry list. |
| `-block NAME` | Data block to read, for a CIF holding more than one. |
| `-force` | Overwrite an existing `INSOD` or `SGO`. |
| `-q` | Only report errors. Notes and warnings still go to standard error. |

Only standard Python 3 is needed — no machine-learning stack.

#### The supercell and the composition

The part worth checking is the substitution count. The number of target sites is
not written in the CIF: it is the site multiplicity the space group generates,
times `na*nb*nc`. `sod_cif2sod.sh` computes it the way `combsod` does, then asks
whether the composition fits.

An occupancy is read as the simplest fraction consistent with the precision the
file was written to, so `0.333` is treated as 1/3 rather than 333/1000. The
supercell matches exactly when the number of target sites is a multiple of that
fraction's denominator. When it is not, the run stops and says which supercells
would work:

```
Error: the 1x1x1 supercell has 4 target sites, which cannot express x = 1/5 (0.2):
that needs a multiple of 5 sites. The nearest is 1/4 = x 0.25, off by 0.05.
  Supercells that do match exactly: 1x1x5 (20 sites, 4 substitutions); ...
  Pass -nearestx to accept the nearest composition this supercell can express.
```

With `-nearestx` the same text becomes a warning and the nearest count is used.

#### Primitive cells, and why the supercell shrinks

A CIF of a centred structure is written in the conventional cell, but the cell
you usually want to build a supercell from is the primitive one. `-primitive`
reduces it first, so `-supercell` multiplies the primitive cell:

```bash
sod_cif2sod.sh alpha-Li2TiO3.cif -primitive -range -supercell 3 3 3
```

For α-Li₂TiO₃ (rock salt, `Fm-3m`, Li/Ti disordered on the cation site) that is
the difference between a 54-atom supercell and a 216-atom one, and between an
enumeration that finishes and one that does not.

The reduction is derived, not tabulated: the centring vectors are the symmetry
operators whose rotation is the identity, and a basis of the lattice they
generate together with the cell edges is found by Hermite reduction and then
shortened to the most symmetric equivalent basis. F, I, C/A/B and R are all
handled by the same code, and the operators are transformed with it — 192
become 48 for `Fm-3m`, matching `sgo/225_primitive.sgo` exactly.

#### Substitution counts and the recursive path

`-range` writes `nsubs` as `0:N` rather than `N`. That is not cosmetic. With a
bare count, `combsod` enumerates C(sites, N) configurations directly; with a
range it builds each level recursively from the one below. For the 27-site
Li₂TiO₃ supercell the direct route is C(27,9) = 4 686 825 configurations, while
the recursive one reaches the same 4023 inequivalent configurations from n08's
1984 in about ten seconds.

#### Where the SGO comes from

The CIF's own `_space_group_symop_operation_xyz` loop (or the older
`_symmetry_equiv_pos_as_xyz`) is used when present, and is the case that needs no
guessing: those operators are written in the same setting as the coordinates
beside them. A CIF carrying only a space group number falls back to the `sgo/`
library, and a message says which file was used. `-sgo` overrides both.

Whatever the source, the operators are checked against the cell: a rotation must
preserve the lattice metric, which is what catches an operator set for the wrong
setting of the right space group — unique axis *c* read against a unique-axis-*b*
cell, say. That mistake is otherwise invisible, since the resulting `INSOD` runs
perfectly and enumerates a different crystal.

#### What it does not do

One disordered sublattice with two occupants: A/B, or A/vacancy. Multi-target,
multi-nary and molecular substitutions are all expressible in `INSOD` and none of
them are inferred — a CIF carrying them is reported rather than half converted,
and the `INSOD` is written by hand as in the examples above. Choosing the
supercell is still yours; the tool only tells you whether the one you chose fits.

### Choosing the calculator: FILER

The FILER value in INSOD controls which type of calculation input files are generated:

| FILER | Code | Template file needed |
|------:|------|----------------------|
| -1 | (none — no files generated) | — |
| 0 | CIF (P1, one per config) — also the input read by `sod_mace_run.sh` | — |
| 1 | GULP | `template_input.gin` |
| 2 | LAMMPS | `template_in.lammps` |
| 11 | VASP | — (no template; SOD generates `POSCAR` directly) |
| 12 | CASTEP | `template_castep.cell` |
| 13 | Quantum ESPRESSO | `template_pw.in` |

### Template file philosophy

For each supported calculator (FILER > 0, except for FILER = 11 - VASP), the user provides a single template file in the working directory. The template should look as much as possible like the real input file that will later be run, with two kinds of SOD-specific additions:

- **`@configuration_structure@`** — a token on a line by itself, marking where SOD inserts the configuration-specific structure block (cell parameters and atomic positions). It is mandatory, and must appear exactly once and alone on its line, for GULP, CASTEP and Quantum ESPRESSO. **LAMMPS is the exception**: the structure goes into the separate `conf.data` file, so `template_in.lammps` neither needs nor uses this token.
- **`@configuration_number@`** — an optional token that can appear anywhere (e.g. in titles or output file names) and is replaced by the zero-padded configuration index.

All calculator-specific settings — force-field parameters, k-points, convergence thresholds, output directives — remain in the template unchanged. SOD only inserts the structure.

For GULP, CASTEP and QE, template files follow the naming convention `template_<real_output_name>`, so the generated file name is immediately obvious:

| Input file | Generated file in each `cYY/` |
|------------|-------------------------------|
| `template_input.gin` | `input.gin` |
| `template_in.lammps` | `in.lammps` (+ `conf.data`) |
| `template_castep.cell` | `castep.cell` |
| `template_pw.in` | `pw.in` |

### Calculator-specific notes

**GULP** (`template_input.gin`): The template must contain `@configuration_structure@` on a line by itself; SOD replaces it with the `cell`, `frac` and atom-type block. If the template contains a `library` directive, SOD reads the library, extracts only the entries needed for the atom types in the problem, and writes a reduced copy of the library into each configuration folder so that each folder is self-contained. If the force field is defined inline in the template, no library file is copied. If any SOD species label differs from the corresponding GULP atom type, add mapping comment lines to the template of the form `# sod_type_map <SOD_species> <GULP_type>`.

**LAMMPS** (`template_in.lammps`): The user provides `template_in.lammps`, a LAMMPS run script containing `read_data conf.data` and all force-field settings. SOD copies it into each `cYY/` folder with only two modifications: `# sod_type_map` lines are stripped (they are SOD directives, not valid LAMMPS syntax), and the optional token `@configuration_number@` is replaced if present. Everything else — force-field coefficients, masses, charges, run commands — is copied verbatim. SOD also generates a `conf.data` file in each folder containing the configuration-specific structural information.

To generate `conf.data`, SOD needs to know which LAMMPS numeric type corresponds to each SOD species. **SOD cannot infer this automatically.** The user must provide explicit mapping comment lines in `in.lammps` of the form:

```
# sod_type_map <SOD_species> <role> type=<N> [bond_type=<M>]
```

where `<role>` is `core` or `shell`. One `core` line is required for every SOD species. A `shell` line (with `bond_type=<M>`) is additionally required for any species represented as a core–shell pair. SOD will stop with an error if any species has no mapping.

**VASP**: No template is needed. SOD generates `POSCAR` into each `cYY/` folder. If an `INCAR` is present alongside `INSOD` it is copied into every `cYY/` folder; if it is absent SOD prints a warning and still generates the input files. The user must supply `KPOINTS` and `POTCAR` (and `INCAR`, if not provided at the `INSOD` level) in each folder separately.

**CASTEP** (`template_castep.cell`): The template is a normal `.cell` file. SOD replaces `@configuration_structure@` with the `%BLOCK LATTICE_CART` and `%BLOCK POSITIONS_FRAC` blocks. The user must supply the `.param` file separately (it is not managed by SOD).

**Quantum ESPRESSO** (`template_pw.in`): The template is a normal `pw.x` input. SOD assumes `ibrav = 0` and replaces `@configuration_structure@` with `CELL_PARAMETERS` and `ATOMIC_POSITIONS` blocks. The user defines `ATOMIC_SPECIES` in the template; SOD does not modify it. Pseudopotential files are not copied by SOD.

**MACE** (FILER=0): No template is needed and no external calculator is run.
SOD writes `configuration.cif` into each `cYY/` folder, and `sod_mace_run.sh`
evaluates those structures directly with the MACE machine-learning interatomic
potential, writing `nXX/ENERGIES` in the usual two-column format. See
[the MACE section below](#mace-machine-learning-potential-energies).

### Running the combinatorics: sod_comb.sh

Once `INSOD`, `SGO` and any template file are in place, run:

```bash
sod_comb.sh
```

#### Symmetry data without enumeration: `sod_sym.sh`

```bash
sod_sym.sh
```

This writes `supercell.cif`, `EQMATRIX`, `OPERATORS` and `OUTSYM`, but no `ENSEMBLE`. `OUTSYM` lists the exact number of symmetry-independent configurations for every composition requested in `INSOD`, calculated with Burnside's lemma; unlike enumeration, this remains feasible when the number of configurations exceeds a machine integer. For example18, C(192,96) is about 3.61×10⁵⁶, while `OUTSYM` reports 117506507430786971188320547209314740388796591493025338 symmetry-independent configurations. `sod_comb.sh` runs `sod_sym.sh` first. Workflows needing `EQMATRIX` also run it automatically if symmetry files are missing. The former `sod_comb.sh -eqmatrix-only` remains an alias for this symmetry-only operation.

### Output of sod_comb.sh

- When the programme finishes, it writes to the standard output the total number of configurations and the number of independent configurations according to the crystal symmetry, plus some other useful information.


- It writes the data file *ENSEMBLE* (called *OUTSOD* in versions before 0.80), which contains information on the independent configurations (one line for each configuration). The first number is the index of the configuration, the second is its degeneracy, and the next numbers are the substitution sites.

- *ENSEMBLE* is written in format version 3, whose first line reads `Enumerated ensemble: 71 configurations; sum_degeneracies = 35960` (or `Uniform random ensemble: ...` / `Metropolis ensemble (300.0 K): ...`), followed by one target line per substituted sublattice, a column-header comment, and the configuration rows. This is the only format SOD reads. The version 2 files written before 0.80 (a `#` comment header followed by `N substitutions in M sites`) are no longer accepted; regenerate the level with `sod_comb.sh` or `sod_random.sh`.

- The preceding `sod_sym.sh` stage writes *EQMATRIX*, which records how each supercell operator transforms each target atom position, and *OUTSYM* with the expected orbit counts.

- For all calculators, SOD creates a folder `nXX/` (where XX is the zero-padded number of substitutions, e.g. `n04`) and inside it one folder `cYY/` per configuration (e.g. `c1`, `c01`, `c001` depending on total count). Each `cYY/` folder contains the complete input for that configuration. For GULP, LAMMPS, CASTEP, QE, and VASP, a `job_sender` script is written in SODPROJECT to run the generated configurations. For CIF (FILER=0), only the `configuration.cif` files are written; no `job_sender` is created. This naming convention is used by the other SOD scripts for statistics and energy extrapolation.

From Python, `pysod.run.gener(level)` checks the calculator inputs expected for
the selected configurations. It regenerates them if a file is missing or older
than the ensemble, project inputs, molecule files or calculator template.
Other files such as `OUTCAR` do not count as evidence of generation.

When `sod_comb.sh` or `sod_gener.sh` reruns with an existing `ENERGIES`
table, it records checksums of the existing ensemble and generated inputs
before changing them. If those files change, `sod_stat.sh` refuses the old
table and names a changed file. Identical reruns keep the table usable.
The record stays in `.sod-energy-inputs` beside `ENERGIES`.

Recalculate the affected configurations before replacing `ENERGIES`. If
the verified replacement is byte-for-byte identical to the old table, remove
`.sod-energy-inputs` in that level after confirming the recalculation. Tables
without a matching record remain readable as unverified. The record detects
changes to files already present at regeneration. Verifying which inputs an
external calculator used requires records from the calculator run.

### Running the calculations: job_sender

For an external calculator, `sod_comb.sh` and `sod_gener.sh` write
`job_sender` in SODPROJECT. It runs the configurations from that generation
request. For example, after `sod_gener.sh -choose 1`, it runs configuration 1
from the selected ensemble.

```bash
./job_sender
```

The script reports each failed configuration, continues with the remaining
jobs and returns a nonzero status if any job fails.
Regenerate older copies of `job_sender` with `sod_gener.sh` to capture the
current selection.

By default `job_sender` calls the bare command name for each calculator. If your installation uses a different executable name or wrapper, set the appropriate environment variable in your `~/.bashrc` (it is inherited by `job_sender` from your interactive shell):

| Variable | Default | Calculator |
|---|---|---|
| `SOD_VASP` | `vasp` | VASP |
| `SOD_GULP` | `gulp` | GULP |
| `SOD_LAMMPS` | `lmp` | LAMMPS |
| `SOD_CASTEP` | `castep` | CASTEP |
| `SOD_QE` | `pw.x` | Quantum ESPRESSO |

For example, if VASP is installed as `vasp_std`:

```bash
export SOD_VASP=vasp_std
```

For VASP, a newly generated `job_sender` records checksums of the level's
`ENSEMBLE`, the configuration's `POSCAR`, `INCAR`, `POTCAR` and `KPOINTS`,
and the resulting `OUTCAR`. `sod_vasp_ener.sh` checks the record before
collecting the energy. When the inputs or output differ, collection fails for
that level and preserves its previous `ENERGIES`. On successful collection,
verified rows carry provenance comments that `sod_stat.sh` checks against
the current inputs, even when the `OUTCAR` has been archived.

VASP outputs with no run record remain usable and are reported as unverified.
If you switch to launching VASP externally, archive any old `.sod-vasp-run`
record alongside its old `OUTCAR`. A level with no extractable energy keeps
its existing table. Partial tables remain usable for calibration.
A forcibly terminated runner can leave an empty `.sod-vasp-lock` directory.
Confirm the calculator has stopped before removing that directory and rerunning.

## Directory structure and script calling levels

SOD uses the following directory hierarchy:

```
SODPROJECT/               ← working directory: INSOD, SGO, template files, ENSEMBLE, EQMATRIX
  n01/              ← one folder per substitution level (zero-padded)
    ENSEMBLE
    ENERGIES
    c01/  c02/ ...  ← one folder per inequivalent configuration
  n02/  n04/ ...
  x250/             ← grand-canonical working folder (user-created, one per composition)
    INGC
```

The table below specifies from which directory each post-processing script should be called. Scripts marked **SODPROJECT/ or nXX/** detect their calling level automatically: run from SODPROJECT/ to process all substitution levels at once, or from a specific `nXX/` folder to process only that level.

| Script | Call from | What it does |
|---|---|---|
| `sod_cif2sod.sh` | anywhere | Writes `INSOD` and `SGO` from a disordered CIF, for a supercell you choose |
| `sod_comb.sh` | SODPROJECT/ | Runs combinatorics and generates calculator input files |
| `sod_sym.sh` | SODPROJECT/ or below | Generates symmetry files and exact Burnside orbit counts, without enumeration |
| `sod_gener.sh` | SODPROJECT/ or nXX/ (incl. `nXX/random/`) | Re-generates calculator input files from existing ENSEMBLE (skips combinatorics; useful to regenerate files after changing FILER or template). `-first N`, or `-choose` with configuration indices or a selection label (`bestSQS`, `lowestENERGY`, `highestENERGY`, `random`) optionally followed by how many to take |
| `sod_gulp_ener.sh` | SODPROJECT/ or nXX/ | Extracts final energies from GULP `output.gout` files |
| `sod_vasp_ener.sh` | SODPROJECT/ or nXX/ | Extracts final energies from VASP `OUTCAR` files |
| `sod_castep_ener.sh` | SODPROJECT/ or nXX/ | Extracts final energies from CASTEP `castep.castep` files |
| `sod_qe_ener.sh` | SODPROJECT/ or nXX/ | Extracts final energies from QE `pw.out` files (converts Ry→eV) |
| `sod_gulp_free.sh` | SODPROJECT/ or nXX/ | Extracts vibrational free energies from GULP output |
| `sod_gulp_single_ener.sh` | SODPROJECT/ or nXX/ | Extracts single-point energies from GULP output |
| `sod_gulp_cell.sh` | SODPROJECT/ or nXX/ | Extracts cell parameters from GULP output → `CELL` file |
| `sod_vasp_cell.sh` | SODPROJECT/ or nXX/ | Extracts cell parameters from VASP `CONTCAR` files → `CELL` file |
| `sod_vasp_mag.sh` | SODPROJECT/ or nXX/ | Extracts magnetic moments from VASP `OUTCAR` files |
| `sod_stat.sh` | SODPROJECT/ or nXX/ | Runs canonical statistical mechanics (`statsod`) |
| `sod_gcstat.sh` | x???/ | Runs grand-canonical statistical mechanics (`gcstatsod`) |
| `sod_cpme.sh` | SODPROJECT/ | CPME energy extrapolation (up to 4-body motif expansion) |
| `sod_cefit.sh` | SODPROJECT/ or nXX/ | Scan, cross-validate and fit a binary cluster expansion |
| `sod_mc.sh` | SODPROJECT/ | Monte Carlo sampling with CPME or CE (reads INMC) |
| `sod_mcobs.sh` | nXX/MCT_TTTK/CPMEx/ | Pair correlations and Warren–Cowley from saved CPME visits |
| `sod_mcstat.sh` | nXX/ | Thermodynamic integration over CPME or CE Monte Carlo outputs |
| `sod_sqs.sh` | SODPROJECT/ or nXX/ | Runs SQS analysis (`sqssod`); scores configurations by pair correlation deviation |
| `sod_gqs.sh` | SODPROJECT/ or nXX/ | Runs GQS analysis (`gqssod`); extends SQS to multiple temperatures with thermal averaging |
| `sod_cell2data.sh` | SODPROJECT/ or nXX/ | Converts each level's `CELL` of relaxed cell parameters into the positional `DATA` file `sod_stat.sh` averages |
| `sod_atomdata2peaks.sh` | SODPROJECT/ or nXX/ | Converts per-atom `cYY/ATOMDATA_PRED` (or `ATOMDATA`) values into the level's positional `PEAKS` file for `sod_p2s.sh` |

## MACE machine-learning potential energies

Instead of generating input for an external calculator and running it, SOD can
evaluate the configurations itself with the [MACE](https://github.com/ACEsuit/mace)
machine-learning interatomic potential. Generate the configurations with
`FILER = 0` so each `cYY/` folder holds a `configuration.cif`, then run:

```bash
sod_mace_run.sh                 # single-point energies for every nXX/ level
sod_mace_run.sh -relax          # fixed-cell relaxation as well
sod_mace_run.sh -relax -relaxcell -lattice cub    # relax the cell too, and write CELL
```

The result is an ordinary `nXX/ENERGIES` file in the same format the
`sod_*_ener.sh` collectors produce, so `sod_stat.sh` and the rest of the
post-processing consume it unchanged. Structures are evaluated in GPU batches,
which is what makes this practical for whole ensembles: on the
`example01/FILER0_mace` reference workload, relaxing all 71 configurations takes
about two seconds.

**An interrupted run picks up where it stopped.** A level can be thousands of
relaxations, so a rerun does not repeat what is already there: an existing
`ENERGIES` written with the same settings is continued, and only the
configurations it does not already hold are computed. `ENERGIES` records what
its numbers were computed with, and a file from a *different* calculation — a
different model, or a relaxation at another `-fmax` — is refused as before
rather than mixed into this one. A configuration counts as done only when
everything the run owes it is there: its energy, its relaxation-table row, its
relaxed structure, its enthalpy under pressure. `-force` recomputes everything.

New runs store SHA-256 hashes of each input structure and any local checkpoint
in the `# resume:` comment. Changing a file in place invalidates reuse of the
level. Older energy files without these hashes remain usable for analysis.
To replace them, back up the results you want to keep and use `-force`.

Results are written **as they finish** rather than at the end of the level, so
a run that is killed part way resumes from its last flush and a long level
reports progress as it goes:

```
  496/4222 relaxed (12%), 2.3 min elapsed, ~16.9 min left at this rate
```

A finished project can also be re-run with *different* output options, which is
how you get a `CELL` for a calculation that is already done: `-lattice` reads
each cell back from the relaxed structure rather than recomputing anything, and
a rerun with fewer options than before is not refused when there is nothing left
to compute, because nothing it leaves behind can then be out of date.

This is an **optional** component. It needs a separate Python stack (torch, ASE,
mace-torch, NVIDIA ALCHEMI) and a CUDA GPU; nothing in the compiled programs or
the shell wrappers requires it, and SOD is fully usable without it. Like the
other Python tools it is importable — `pysod.mace.run.evaluate` — for a notebook
or driver script.

Full documentation — installation, every option, the `mace_run_settings.yaml` file,
variable-cell relaxation and target pressure, accuracy and measured performance —
is in **[pysod/README.md](pysod/README.md)** and `docs/mace.rst`.

## Choosing which configurations to calculate

An enumerated ensemble is almost always bigger than the number of expensive
calculations you can afford. `sod_mace_confselect.sh` picks which subset to spend
them on, using the frozen descriptors of a pretrained MACE model — which cost no
DFT, so the choice is made *before* committing to any of it:

```bash
sod_mace_confselect.sh -fraction 0.10 -elements Sn -include endmembers
sod_mace_confselect.sh -coverage 0.80 -n 100 -elements Li   # cover 80%, at most 100
sod_mace_confselect.sh -n 200                        # cover every atom
```

It is deliberately ignorant of what you are going to calculate. Choosing
configurations for DFT NMR shifts, for core-level binding energies, or for
energies and forces to fine-tune a potential with, is the same problem: cover the
atomic environments the ensemble contains with as few calculations as possible.
Name an element with `-elements` and only that element's environments are
covered; `-elements all`, the default, counts every atom, which is what
fine-tuning on energies and forces wants. Commas or spaces both work.

Configurations you already know you want — the composition endmembers, or ones
you calculated last year — go in with `-include`, and are honoured by any
strategy. That happens inside the selection rather than by taking a union
afterwards, so the strategy spends its budget only on ground the required
configurations do not already cover.

The default `coverage` strategy is a **facility-location** objective over
per-atom MACE descriptors: every atom in the ensemble gets a rotation-invariant
descriptor row, and the chosen subset is the one that minimises how far the
ensemble's typical environment sits from the nearest environment you actually
calculated. Configurations are the unit, because a calculation hands over a
whole cell at once. The objective is submodular, so greedy selection is within
63% of the best possible subset of that size, and each pick can only gain less
than the one before — which makes the sequence of gains a coverage-against-budget
curve you can read *before* spending any DFT.

It writes a `CONFSELECT` list and a manifest beside it, touches nothing in the
configuration directories, and prints the `sod_gener.sh -choose` command that
generates exactly the chosen ones, one per level it selected from. Running the
same command again reports that the selection is already there rather than
repeating the descriptor pass; changing the budget, strategy, seed or element
filter is refused, naming what differs, and `-force` redoes it. Use `-cache` for
the other case — exploring several budgets, where the descriptors are the same
and only the choice changes. The selection is also available as an importable
workflow, `pysod.mace.confselect.select`, which returns the chosen
configurations and the indices `sod_gener.sh -choose` wants. The workflow is:

```text
sod_comb.sh → sod_gener.sh → sod_mace_confselect.sh → your calculator → sod_mace_finetune.sh
                                                                    → sod_mace_trainlocal.sh
```

Full documentation — how coverage is calculated, the other strategies, and what
to check before trusting one — is in `docs/confselect.rst`.

## Fine-tuning MACE on your own DFT

The DFT you ran on the configurations you chose is already paid for, and it is
exactly the chemistry the rest of the ensemble is made of.
`sod_mace_finetune.sh` fits a MACE foundation model to those relaxations, so
that the potential used to rank the *whole* ensemble knows about *this* system
rather than about materials in general:

```bash
cd SODPROJECT
sod_mace_finetune.sh scan                    # what DFT reference data is here
sod_mace_finetune.sh crossval -folds 5       # how good would a fine-tune be?
sod_mace_finetune.sh train                   # the model you deploy
sod_mace_run.sh -checkpoint finetune/mace_finetuned.model -relax
```

The last line is the point: `train` exports a native MACE checkpoint, and
`sod_mace_run.sh -checkpoint` reads it, so the improved potential re-ranks
every configuration with no new file format in between. On the LiTa₂PO₈ set the
tool was developed against — 90 DFT relaxations of a 48-atom cell — fine-tuning
cut the held-out ranking error from 46.2 to 4.7 meV per cell and the force error
from 0.059 to 0.012 eV/Å.

It reads one file per configuration: `vasprun.xml` (preferred), `OUTCAR`, or any
ASE-readable trajectory, and it uses **every ionic step**, because a trajectory
carries far more force information than its endpoint alone. A tree in which most
`cYY/` directories hold no DFT is the normal case, not an error — that is what a
`sod_mace_confselect.sh` selection leaves behind — and `-configs CONFSELECT`
narrows the training set to a selection when the tree holds more than you want.

`crossval` is where any number you quote should come from: every configuration
is scored by the fold that never trained on it. `train` has seen everything, so
its accuracy is not measurable on that data.

Full documentation — the DFT files to copy back from an HPC, the settings file,
and the measured basis for every default (frame sampling, the step budget,
scoring at the DFT geometries, layer freezing rather than multi-head replay) —
is in `docs/finetune.rst`.

## Per-atom properties from sparse DFT labels

`sod_mace_run.sh` gives every configuration an energy. `sod_mace_trainlocal.sh`
answers a different question: given expensive DFT values for a *site-resolved*
property — an NMR shielding or chemical shift, a core-level binding energy —
calculated for only a fraction of the configurations, predict that property for
every atom in the whole ensemble.

Put the values you have in an `ATOMDATA` file beside the structure, one line per
calculated atom, giving its 1-based position in that structure's atom ordering
and the value:

```text
# atom_index property_value
19  -646.027564
20  -648.436890
22  -647.095304
```

Only some atoms and only some configurations need one. Then:

```bash
sod_mace_trainlocal.sh train -out runs/sn_shift
```

This freezes a pretrained MACE foundation model as a descriptor extractor, fits
one small readout per target element on the labelled atoms, assesses it by
holding out whole configurations, and writes `nXX/cYY/ATOMDATA_PRED` for every
atom of the trained elements everywhere — including configurations that have no
`ATOMDATA` at all. The saved model can then be applied to another compatible
project without any labels:

```bash
sod_mace_trainlocal.sh predict -trained runs/sn_shift/model -out runs/sn_pred
```

**Re-running the same command does not repeat the work.** A finished run records
the arguments it was made with, so a second `train -out runs/sn_shift` reports
that the run is already there and stops without loading a model. Changing
something that would change the result — a different `-alpha`, `-elements`, or
label file — is refused instead, naming what differs, and `-force` redoes the run
either way. The same holds for `predict`. This is what makes the tool usable in
the middle of a workflow with DFT in it: such a workflow is run, abandoned for a
week and resumed, not completed in one sitting.

Both commands are skins over importable functions — `pysod.mace.trainlocal.train`
and `.predict`, which take arguments and return objects — so a notebook or driver
script can run the same workflow without shelling out. See `docs/trainlocal.rst`.

Splits are **by configuration, never by atom**. A DFT calculation of a
site-resolved property returns a value for every target atom in that
configuration at once, so those atoms share a calculation and are not
independent samples; splitting them across a train/test boundary would report an
error nobody could reproduce on a configuration they had not already calculated.

### From predicted values to a spectrum

The predictions are per atom; a spectrum is per configuration. `PEAKS` is the
bridge SOD already had — one line per configuration, one number per peak, read
positionally by `peaks2spec` — so `sod_atomdata2peaks.sh` converts one to the
other and the existing spectra chain is unchanged:

```bash
sod_mace_trainlocal.sh train -out runs/sn_shift   # writes cYY/ATOMDATA_PRED
sod_atomdata2peaks.sh                             # writes nXX/PEAKS
sod_p2s.sh                                        # in each nXX/: SPECTRA, XSPEC
sod_stat.sh                                       # ensemble average → ave_spectra.dat
```

`ATOMDATA` and `PEAKS` are two renderings of the same numbers, not competing
formats: `ATOMDATA` names the atom each value belongs to, which is what training
on a sparse subset requires, while `PEAKS` is anonymous and rectangular, which is
what broadening a whole level requires. Use `-file ATOMDATA` to convert measured
labels rather than predictions, or `-file ATOMDATA,ATOMDATA_PRED` to prefer
measured labels in each configuration and use predictions where measurements
are absent. The selected sources and their counts are reported. Every chosen
file must supply the same number of values per configuration.

Because `PEAKS` rows are positional — row *m* is broadened and then weighted by
configuration *m*'s degeneracy — a single missing configuration would shift every
later row onto the wrong degeneracy and still produce a plausible average. So
coverage is checked against the level's `ENSEMBLE` first, and an incomplete level
is an error rather than a file. A level with no atom of the target element (n16
in example21) has no spectrum and is skipped explicitly.

Unlike the other tools here, this one needs no machine-learning stack at all: it
is text in, text out, and runs under any Python 3. Running it twice is harmless:
a `PEAKS` identical to what the conversion would write is left alone, while one
that differs is refused without `-force`, so nothing is overwritten silently and
a re-run pipeline does not fail for having succeeded before. It is importable as
`pysod.atomdata2peaks.convert`.

Like `sod_mace_run.sh` this is **optional**, and it does not need NVIDIA ALCHEMI —
torch, ASE and mace-torch are enough, and a CPU is sufficient. See
`examples/example21` for a worked example on real DFT data, and
**[pysod/README.md](pysod/README.md)** and `docs/trainlocal.rst` for the settings
file, every option, the validation policy and what the results do and do not
mean.

## NMR chemical shifts from VASP

`sod_mace_trainlocal.sh` learns a per-atom property from sparse labels in
`cYY/ATOMDATA`. `sod_vasp_nmr.sh` writes those labels from a VASP calculation
run with `LCHIMAG = .TRUE.`:

```bash
sod_vasp_nmr.sh -show ref_LiCl/OUTCAR             # sigma for the standard
sod_vasp_nmr.sh -element Li -reference 90.9856    # label the configurations
sod_mace_trainlocal.sh train -elements Li         # learn the rest
sod_atomdata2peaks.sh                             # nXX/PEAKS
```

A shift is `delta = sigma_ref - sigma`, so `-reference` must come from a
calculation with the same PAW datasets, cutoff and `LCHIMAG` settings as the
configurations. `-show` prints the shieldings in one OUTCAR and is the one mode
that runs outside a SODPROJECT, since a reference compound is calculated outside
the project that references it.

VASP 6.6 writes a per-ion shielding summary; VASP 6.4.3 and earlier write
separate valence-only and valence-and-core CSA tables with the opposite
isotropic sign. `sod_vasp_nmr.sh` accepts both layouts and returns shieldings
with one sign convention, using the valence-and-core table for legacy output.
A legacy OUTCAR containing only the valence-only table is refused because its
missing core contribution would corrupt the referenced shift. Legacy `span`
and `skew` are reported as printed; only isotropic shieldings have been checked
against matching calculations in both versions.

Atom order is checked rather than assumed. `ATOMDATA` indices refer to the atom
order of the structure SOD wrote, while VASP's POSCAR regroups atoms by element,
so ion N is usually not atom N. Each ion is matched to a structure atom by
position; an ambiguous match is an error. An element-based check would not do —
the failure that matters most, atoms of one element permuted among themselves,
passes it and leaves a plausible-looking but wrong spectrum.

Only configurations that have an OUTCAR are labelled. Sparse labels are the
premise of the surrogate, so a partly calculated level is normal here.

See [docs/vasp_nmr.rst](docs/vasp_nmr.rst) for the full option list.

## Configurational averages and thermodynamics

In order to calculate configurational averages and obtain thermodynamic quantities, you need to execute the script:

```bash
sod_stat.sh
```

which requires 4 input files:

- *ENSEMBLE*, which was the output from sod_comb or sod_mc

- *TEMPERATURES*, a list of temperatures for the Boltzmann statistics, in one column, e.g.:

```bash
300
600
1000
1250
1500
1750
2000
```

(if the TEMPERATURES file does not exist, sod_stat calculates thermodynamic properties at T=0K, 300K, 1000K and in the limit of a very high temperature).

  `statsod` reads `TEMPERATURES` from the directory it runs in, which is the level. Running `sod_stat.sh` from SODPROJECT processes every `nXX/` in turn, so each level needs its own copy — see `examples/example04`, where all nine carry one.

  If ENSEMBLE contains a Metropolis sampling-temperature header from `sod_mc.sh`,
  `statsod` treats the sample as already Boltzmann-biased: it ignores
  `TEMPERATURES`, uses the sampling temperature from ENSEMBLE, and assigns
  probabilities as `P_m = Omega_m / sum_m Omega_m`. For enumeration and Uniform
  MC output, the sampling temperature is absent or `-1`, and `statsod` uses the
  ordinary Boltzmann form `P_m = Omega_m * exp(-E_m/kT) / Z`. For Metropolis
  samples, `statsod` reports probabilities and averages at the sampling
  temperature; free energy and entropy are not evaluated from the biased sample.

- *ENERGIES*, which contains the energies of the configurations in two-column format: `m  E_nm`, where `m` is the configuration index (matching the ENSEMBLE file) and `E_nm` is the energy in eV. Lines starting with `#` are treated as comments and ignored, and the explicit `m` index identifies which configuration each energy belongs to, so rows need not be in order. `statsod` (like `gcstatsod` and `mcstatsod`) requires an energy for **every** configuration of the level and stops with `missing energies for N configuration(s)` otherwise; the indexed format allows a partial file because CPME calibration reads only the configurations listed in `calib_config_list`. There are some scripts in `ROOTSOD/sod(version)/bin/` to help you produce this file:

   1. If you are using GULP, the script  ```sod_gulp_ener.sh``` will extract all the internal energies, assuming the output file is named `output.gout` in each `cYY/` folder. For constant-pressure calculations, ```sod_gulp_enth.sh``` writes a separate `ENTHALPIES` file; a level whose outputs carry no `Pressure*volume` term was run at zero pressure, where H = E, so no `ENTHALPIES` is written and a stale one is removed. If you have calculated vibrational free energies for each configuration, ```sod_gulp_free.sh``` will extract these.

   2. If you are using VASP, the script ```sod_vasp_ener.sh``` will extract all the internal energies, assuming the output file is named `OUTCAR` in each `cYY/` folder. For constant-pressure calculations, ```sod_vasp_enth.sh``` writes a separate `ENTHALPIES` file using `energy(sigma->0) + P V`; an OUTCAR with no `P V=` line was run without `PSTRESS`, so it contributes no enthalpy, and a level with no such line anywhere writes no `ENTHALPIES` at all.

   3. If you are using CASTEP, the script ```sod_castep_ener.sh``` will extract all the energies, assuming the output file is named `castep.castep` in each `cYY/` folder.

   4. If you are using Quantum ESPRESSO, the script ```sod_qe_ener.sh``` will extract all the energies, assuming the output file is named `pw.out` in each `cYY/` folder.

   5. If you are using MACE, no extraction step is needed: ```sod_mace_run.sh``` computes the energies and writes `ENERGIES` itself. See [pysod/README.md](pysod/README.md).

   All scripts derive the configuration index `m` from the `cXX` directory name and print a warning if energies are missing for some configurations. `ENTHALPIES` uses the same two-column indexed format as `ENERGIES`, but it is a separate file so ordinary energy-based post-processing keeps its existing meaning.

   The GULP final- and single-point-energy, VASP, CASTEP and Quantum ESPRESSO extractors write a new table once a level yields at least one energy. An empty extraction reports an error and preserves the previous table for that level. When run from SODPROJECT, the extractors process the other levels and finish with a non-zero status if any level fails.

- *DATA*, which contains *ncol* columns of data to average. The first line contains just the number *ncol* of columns to read. For example:

```bash
2
34.5   4.34
37.7   4.35
35.6   4.38
38.8   4.41
```

The data can be cell lengths, or volumes (please see SOD papers for strategies on how to obtain average cell parameters) or any other observable obtained from the calculations.

For cell parameters the whole chain is scripted. `sod_gulp_cell.sh`,
`sod_vasp_cell.sh` and `sod_mace_run.sh -relaxcell -lattice <system>` write
`nXX/CELL`, and `sod_cell2data.sh` converts each level's `CELL` into its `DATA`
— the same table with its column count on the first line:

```bash
sod_mace_run.sh -relax -relaxcell -lattice cub   # or a calculator + sod_*_cell.sh
sod_cell2data.sh -lattice cub                    # CELL -> DATA, every level
sod_stat.sh                                      # -> nXX/ave_data.dat
```

`-lattice` is optional there and only checks the column count against the
lattice system, since `CELL` does not record which one wrote it. A level with
no `CELL` is skipped; a `CELL` that does not cover every configuration of its
`ENSEMBLE` is refused, for the reason in the note below; and a `DATA` that
differs from what the conversion would write is refused without `-force`,
because `DATA` may hold an observable that has nothing to do with the cell.

``CELL`` rows have no configuration-index column.  Therefore the VASP, GULP,
and MACE cell extractors write ``CELL`` only when their results cover every
configuration ``1..N`` in the level's ``ENSEMBLE``.  Sparse calculations such
as a CPME calibration subset can still produce an indexed ``ENERGIES`` file,
but the cell extractors warn and skip ``CELL`` rather than write misaligned
positional data.

At 0 K, all configurations at the exact minimum energy share the probability
in proportion to their degeneracies. If their degeneracies sum to G, the
residual entropy is k_B ln(G), including when one representative accounts for
several ground states. The same probabilities weight observables and spectra.

Use one finite, non-negative temperature per line. An empty or malformed
temperature list stops the calculation. Each energy must be finite and its
configuration index unique and in range. A trailing `#` comment is allowed.
The canonical calculation sizes its arrays from the temperature list and
the declared number of DATA columns.

`sod_stat.sh` writes probabilities.dat and thermodynamics.dat, whose content is self-explanatory. It additionally writes ave_data.dat when a DATA file is present, and ave_spectra.dat when SPECTRA and XSPEC are present. The infinite-temperature limit is always reported as a final row, whether or not TEMPERATURES is supplied.


Important note: While configurational averages (e.g. of cell parameters and enthalpies) tend to converge very quickly with supercell size, entropies and free energies, which are not defined by averaging, converge very slowly with supercell size, and are generally in large error when using the SOD method. We therefore do not recommend using SOD for the calculation of entropies and free energies, unless appropriate correcting procedures have been used.

## Grand-canonical analysis

From version 0.51, it is possible to do statistics in a grand-canonical ensemble, i.e. including results from supercells with different compositions. Please see example04 (perovskites) and example05 (pyrochlore).

Create a directory such as `x250/` alongside the composition directories
`nXX/`. Put `INGC` there and, optionally, a `TEMPERATURES` file for this run.
The level directories supply `ENSEMBLE` and `ENERGIES`, plus `DATA` or
`SPECTRA` when available. A local `XSPEC` supplies the spectra grid when
present. Otherwise, SOD uses the first level that provides one.

In order to do the grand-canonical analysis, you need the grand-canonical input file *INGC*, which has a very simple structure. For example, to set the chemical potential, the first few lines of the file look like this:

```bash
# nsubsmin nsubsmax
0   4
# Specify x or mu, and provide its value
mu -0.5
# Stress corrections flag (lambda=0: no correction; lambda=1: bulk moduli-based correction)
0
```

The stress-corrections flag is **not** optional: `gcstatsod` always reads it, so a file that stops after the `x`/`mu` line aborts with a read error.

You can specify the fraction of substituted sites, `x = nsubs/npos`, and SOD uses bisection on the chemical potential at each temperature. The requested composition must lie strictly between the lowest and highest compositions included in `INGC`. If the calculated probabilities do not reproduce that composition, the run fails and preserves previous results. For example:

```bash
# nsubsmin nsubsmax
0   4
# Specify x or mu, and provide its value
x 0.25
# Stress corrections flag (lambda=0: no correction; lambda=1: bulk moduli-based correction)
0
```

In this example, x=0.25 corresponds to 2 substitutions in the canonical example, but in the grand-canonical analysis of the example, all compositions from 0 to 4 substitutions are included. 

To run the grand-canonical analysis, type:

```bash
sod_gcstat.sh
```

Each run checks for known stale energy tables and reads fresh copies of the
project inputs in a temporary directory. After a successful calculation, SOD
updates `probabilities.dat`,
`thermodynamics.dat` and any observable or spectra averages produced for that run.
A failed calculation leaves previous results and other files in the analysis
directory intact. If an earlier average is still present and the current run
does not calculate it, SOD identifies it as a result from an earlier run.

Grand-canonical `TEMPERATURES` entries must be finite and strictly positive.
If the file is absent, SOD uses 300 K and 1000 K. To average observables, supply
`DATA` in every included composition level. Each file must declare the same
column count and contain one row of that width per configuration in ensemble
order.

Finally, it is possible to make a "stress-volume" correction to the energies in the grand-canonical configurational ensemble. This correction is a simple way to account for the fact that if a cell with number of substitutions n (different from xN) contributes to a grand-canonical ensemble representing composition x, there is an additional stress-related energy cost. This is due to the difference in equilibrium volumes at compositions n/N and x. In a physically grounded approximation based on the second-order Birch-Murnaghan (BM2) equation of state, the energy of the stress-volume correction ($ESVC$) is

$ESVC(n,x) = \frac{9}{8} V(x) B(x) \left[ \left(\frac{V(x)}{V\left(\frac{n}{N}\right)}\right)^{2/3} - 1 \right]^2$

where $B(x)$ is the bulk modulus and $V(x)$ is the equilibrium volume at composition $x$, and $V(n/N)$ is the equilibrium volume at the composition of the contributing supercell. This expression is positive definite for any volume departure, reduces correctly to $\frac{1}{2} B(x) (\Delta V)^2 / V(x)$ in the small-strain limit, and requires only $B_0$ as a parameter (implicitly assuming $B'=4$).

It is possible to introduce this correction in the grand-canonical analysis by adding the following lines to INGC (see example5): 

```bash
# Stress corrections flag (lambda=0: no correction; lambda=1: bulk moduli-based correction)
1
# Parameters for volume variation with x: v0, v1, bv (Angstrom^3)
1286.687504  1302.567820  0
# Parameters for bulk modulus variation with x: bm0, bm1, bb (GPa)
150 150 0
```
This setting leads to a simple linear interpolation of the equilibrium volumes and bulk moduli between the solid solution endmembers. A quadratic interpolation is also possible by using non-zero values of the bowing parameters $bv$ and/or $bb$. This functionality has not been well tested yet. If interested in using this correction scheme, please contact the SOD developers for further information. 

## Averaging spectra

Both in the canonical and in the grand-canonical analysis, it is possible to evaluate averages of spectra in the corresponding configurational ensemble. 

Often, what is originally calculated for a given configuration is a list of peaks. In that case, running the "peaks2spectra" code, with the script: 

```bash
sod_p2s.sh
```

will generate the broadened spectra that will be averaged. This requires two input files (with fixed names):

- *PEAKS* contains a list of peaks in each line; each line represents a different configuration (a different spectrum is generated for each configuration)
- *INP2S* contains other info needed to generate the spectra, e.g. xmin, xmax, broadening(sigma), etc. See `example05/n04/INP2S`, which with `example05/n04/PEAKS` regenerates the committed `SPECTRA` and `XSPEC` of that level exactly:
```
 # nconfs
 22
 # peaks
 12
 # xmin
 -680
 # xmax
 -620
 # npoints
 601
 # broadening (sigma)
 0.85
```

`PEAKS` and `INP2S` are provided for levels n00, n01, n02, n04, n13, n14 and n15 of example05; the other levels ship only the resulting `SPECTRA`/`XSPEC`.

That generates two output files:

- *SPECTRA*, where each line contains the generated intensity values in the x grid, for each configuration.
- *XSPEC*, which contains the list of x values at which the intensities are given.

If these files are present within the n??/ folders when running the statistics codes (either ```sod_stat.sh``` or ```sod_gcstat.sh```), then a file with name ```ave_spectra.dat``` will be created with the configurational averages of the spectra at different temperatures.  

## The average structure: sod_sod2cif.sh

Everything above turns an ensemble into numbers. `sod_sod2cif.sh` turns it back
into a structure: the ensemble-average crystal structure, written as a CIF with
fractional occupancies in the symmetry of the parent. That is the object to put
beside a diffraction refinement.

**One average costs nothing, and it is the default.** As the temperature grows
the Boltzmann factors flatten until the energies drop out altogether, leaving
configuration *m* carrying Ω\_*m* / ΣΩ of the average — its degeneracy over
their sum, both of which `ENSEMBLE` already states. So the
infinite-temperature average is defined by the enumeration alone: it needs no
energies, no `sod_stat.sh`, nothing calculated, and `sod_sod2cif.sh` will write
it as soon as `sod_comb.sh` has run. It is the ideal-mixing reference that
every finite temperature is measured against. Any finite temperature does need
the weights `sod_stat.sh` computed, and says so if they are not there.

There are **exactly two places** to run it, and each picks its ensemble from
where it stands:

| Run from | Ensemble | Weights from | Composition |
|---|---|---|---|
| `nXX/` | canonical | `sod_stat.sh` | fixed by the level |
| a directory with an `INGC` | grand-canonical | `sod_gcstat.sh` | floats with T and μ |

Anywhere else it stops and says so. Which of the two is decided by what the
directory contains, not by its name.

```bash
cd n04
sod_sod2cif.sh                       # the infinite-T average: no energies needed

sod_stat.sh                          # statsod writes probabilities.dat
sod_sod2cif.sh -temperature 300      # then any temperature it evaluated

cd ../x750
sod_gcstat.sh                        # first: gcstatsod writes probabilities.dat
sod_sod2cif.sh -temperature 300      # the grand-canonical average structure
```

With no `-temperature` it writes one CIF per temperature block in
`probabilities.dat`, or — when there is no `probabilities.dat` at all — the
infinite-temperature one, which is the only average defined without it. `inf`
asks for that limit explicitly.

```bash
sod_sod2cif.sh -temperature 300 1000 inf
sod_sod2cif.sh -temperature 300 -o average.cif
```

### What it averages, and what it cannot

A SOD configuration in `ENSEMBLE` is a *representative* of a whole orbit of
symmetry-equivalent configurations. Its substituents sit on particular sites;
its symmetry equivalents put them on other sites of the same orbit. So the
average has three parts, and leaving out any one of them gives an answer that
looks reasonable and is wrong:

1. the average over each representative's own orbit,
2. the degeneracy-weighted Boltzmann average between representatives, and
3. expression of the result in the parent symmetry.

The occupancy of every site in one crystallographic orbit is the same, so the
output carries one number per orbit — written as several species sharing a
coordinate, which is how CIF expresses a mixed site.

The result is a **one-body average**: it reproduces average occupancies, and it
does not encode short-range order. Two ensembles whose substituents are
correlated quite differently give the same CIF if their site occupancies agree.

### The cell and the coordinates

When the configurations have been **relaxed**, their cells and coordinates are
averaged as well, over the same weights, and the CIF carries the result instead
of the parent's geometry. Which of three cases a project is in is decided by
what the structure files hold, not by a flag:

| What the relaxations did | What the CIF carries |
|---|---|
| nothing (enumeration only) | occupancies; cell and coordinates are the parent's |
| relaxed the atoms at fixed cell | occupancies and averaged coordinates |
| relaxed the atoms and the cell | occupancies, averaged coordinates and averaged cell |

`-geometry off` averages the occupancies alone, which is what the tool did
before this existed. The relaxed geometry is read from `nXX/cYY/relaxed.cif`,
`relaxed_POSCAR` or `CONTCAR`, whichever is there; `-relaxed NAME` names a
different file. Adding `-lattice` to a finished `sod_mace_run.sh` is not needed
for this — `sod_sod2cif.sh` reads the structures themselves.

```bash
cd n04
sod_mace_run.sh -relax -relaxcell    # or your calculator, relaxed
sod_stat.sh
sod_sod2cif.sh -temperature 900      # cell and coordinates averaged too
sod_sod2cif.sh -temperature 900 -geometry off -o occupancies_only.cif
```

**Why this is not just a mean.** A single relaxed configuration has *lower*
symmetry than the parent: in `example04`, configuration 1 of `n04` relaxes to
a = 7.7616, b = c = 7.7559 Å — tetragonal, in a cubic ensemble. `ENSEMBLE`
stores one representative per symmetry orbit, so averaging the stored
representatives alone would inherit their arbitrary orientation. Since the
energy landscape has the parent's symmetry, every member of an orbit is the
image of the representative under the operator that maps it, and averaging over
the orbit is the same as symmetrising the representative's own value over the
group. That is what `sod_sod2cif.sh` does — to the cell as a metric tensor, and
to the coordinates as displacements — so the answer is a crystal structure in
the parent setting rather than a supercell snapshot.

**A site may be unable to move at all.** Every site of a cubic perovskite is at
a special position whose site symmetry allows no displacement, so the averaged
coordinates are exactly the parent's however far the individual configurations
distorted, and the tool says so rather than printing the residual. A site with a
free coordinate — a pyrochlore's 48f oxygen, a spinel's 32e oxygen — does move,
and the average keeps exactly the component its symmetry allows.

**Where the signal is, when the mean is zero.** The atoms in those
configurations did move; they moved in symmetry-related directions that cancel
in the mean. What survives is the *spread*, and it is written as displacement
parameters — `_atom_site_U_iso_or_equiv`, with an `_atom_site_aniso_U_ij` block
for the sites whose symmetry allows one. These are **static** disorder, not
thermal motion, and the CIF says so in a comment because no tag can: a
refinement absorbs exactly this into its own ADPs, which is the comparison they
exist for. For example04's x = 0.5 perovskite:

```
  La1      La      0.000000  0.000000  0.000000   1.000000   0.000239 Uiso
  Al1      Al      0.500000  0.500000  0.500000   0.500000   0.000000 Uiso
  Fe1      Fe      0.500000  0.500000  0.500000   0.500000   0.000000 Uiso
  O1       O       0.500000  0.500000  0.000000   1.000000   0.000696 Uani
```

The B cations sit on an inversion centre in every configuration and never move
at all. The oxygen does, and only along the B–O–B axis — U₃₃ = 0.0021 Å², U₁₁ =
U₂₂ = 0 — which is the octahedron breathing as the smaller Al replaces the
larger Fe. One tensor per site rather than per species: the average is one-body
in geometry as it is in occupancy.

Coverage is all or nothing: a level where only some configurations have a
relaxed structure is **refused**, because leaving one out does not leave a gap
in the average — it hands that configuration's weight to the others, which is a
different ensemble.

### When it tells you something

**Canonically**, if every substituted site of a target lies in a single symmetry
orbit — the common case, and what most of the examples do — the occupancy is the
composition at every temperature, and the CIF restates the `INSOD`. The tool
says so when that is the situation.

It then earns its keep when substituents can partition between two or more
orbits.
`example02` is the case in point: Al/Fe in magnetite, whose 24 Fe sites are the
8 tetrahedral (8a) and 16 octahedral (16d) sites of the spinel structure. The
Al distribution between them — the inversion — is temperature dependent, and is
exactly what the average structure reports:

```
 > n04 at 300 K  ->  n04/average_300K.cif
     97 inequivalent configurations, 10626 in the full space (enumerated)
     Fe site 1 (8 sites): Al 0.499985   Fe 0.500015
     Fe site 2 (16 sites): Al 0.000007   Fe 0.999993
```

Two targets in one project (Sr on La and Mn on Fe, say) give two orbits the
same way.

**Grand canonically that caveat disappears.** The substituent count is not fixed
there — it floats with temperature and chemical potential — so even a
single-orbit system gives an occupancy that is a real function of the
conditions, which is what a non-stoichiometric sample looks like refined from
diffraction. Running `example05` (one orbit, Zr/Sn on the pyrochlore B site) at
fixed μ:

```
 > x750 at 300 K, grand-canonical over n10..n16  ->  x750/average_300K.cif
     mu = 750.45000000 eV, x = 0.85975395, <n> = 13.756063 substituents
     Sn site 2 (16 sites): Zr 0.859754   Sn 0.140246

 > x750 at 1000 K, grand-canonical over n10..n16  ->  x750/average_1000K.cif
     mu = 750.45000000 eV, x = 0.70026492, <n> = 11.204239 substituents
     Sn site 2 (16 sites): Zr 0.700265   Sn 0.299735
```

The same system read canonically would give 0.875 at both temperatures, and at
every other.

If the `INGC` pins `x` instead of `mu`, `gcstatsod` solves for the μ that
delivers it, and the averaged occupancies come back to that same `x` — a check
across two independent computations rather than an internal one.

### Where the temperatures come from

`sod2cif` reads the weights `statsod` already computed, in
`nXX/probabilities.dat`, rather than recomputing the Boltzmann average itself.
So the temperatures available are the ones in `TEMPERATURES`: asking for
another is an error telling you to add it there and rerun `sod_stat.sh`, not an
interpolation of something nothing evaluated. A Metropolis-sampled `ENSEMBLE`
works too, since `statsod` weights that by Ω/ΣΩ at the sampling temperature and
says so in the file.

### Options

| Option | Meaning |
|---|---|
| `-temperature T [T ...]` | Temperatures in K, or `inf`. Default: every block in `probabilities.dat`. |
| `-o PATH` | Write to this file; only for a single temperature. |
| `-occupancy-cutoff X` | Omit rows below occupancy X. Normalisation and composition are checked first. |
| `-force` | Overwrite an existing output CIF. |
| `-q` | Print only warnings and errors. |

Options can also go in a `sod2cif_settings.yaml` in the directory you run in, or in SODPROJECT.

Version 1 averages occupancies over the parent geometry. Averaging relaxed
cells and relaxed coordinates is not implemented; the tool uses the parent cell
and the parent coordinates, and only the occupancies are thermally averaged.

Like `sod_cif2sod.sh` this needs only a standard Python 3 — no numpy, no ASE, no
machine-learning stack.

## Special Quasirandom Structures (SQS) and Generalized Quasirandom Structures (GQS)

SQS and GQS are methods for identifying configurations that best represent the disorder in a solid solution by comparing short-range ordering statistics to ideal, random mixing values.

### Concept

When modeling disordered alloys, the goal is often to find configurations that most closely resemble **random mixing** with respect to short-range pair ordering. The `sqssod` tool now uses species-resolved pair probabilities: for each pair orbit and species pair `(alpha,beta)`, it compares the observed probability with the independent-random value `x_alpha * x_beta` for the relevant target site(s). This covers binary, multinary, multi-target, and multinary multi-target substitution without allowing species to move onto forbidden sublattices.

- **`sqssod`** identifies the best SQS at a single composition (0 K).
- **`gqssod`** extends this to multiple temperatures, computing thermal averages of pair correlations from energies and temperatures.

### Ensemble source: enumeration or random sampling

`sqssod` and `gqssod` score whatever configurations are listed in `ENSEMBLE` — they do **not** enumerate or search the configurational space themselves. The SQS is simply the best-scoring member of the ensemble you give them. That ensemble can come from either route:

- **Full enumeration** (`sod_comb.sh` → `nXX/ENSEMBLE`): the symmetry-inequivalent configurations at the composition. This guarantees the true best SQS *within the supercell* is present, but is only feasible when the space is small enough to enumerate.
- **Uniform random sampling** (`sod_random.sh` → `nXX/random/ENSEMBLE`): a large random sample of configurations. This is the practical route when the full space is **too large to enumerate** — generate a big uniform ensemble and extract the best SQS from it. Point `sqssod` at the `random/` directory (which holds the sampled `ENSEMBLE`) while `EQMATRIX`, `supercell.cif`, and `INSOD` remain in the parent folder. Random sampling needs no reference energies, so this works before any DFT is run; for GQS, supply `ENERGIES` for the sampled configurations. `sod_random.sh` reads the same `INSOD` substitution model as `sod_comb.sh`, so multinary and multi-target compositions are sampled directly, with `-sym on` folding to colored symmetry orbits.

Once `sod_sqs.sh` has written `OUTSQS`, generate the winning configuration with `sod_gener.sh -choose bestSQS`, run from the directory holding the `ENSEMBLE` that was scored.

`-choose` takes either explicit configuration indices or a selection label naming a rule, optionally followed by how many to take:

```bash
sod_gener.sh -choose bestSQS        # the best one (default)
sod_gener.sh -choose bestSQS 10     # the ten best, in rank order
sod_gener.sh -choose lowestENERGY 5 # the five lowest-energy configurations
sod_gener.sh -choose random 20      # twenty drawn at random, all different
sod_gener.sh -choose 3 7 12         # exactly these three
```

| Label | Selects | Reads |
|---|---|---|
| `bestSQS` | the best-ranked configurations | `OUTSQS` (from `sod_sqs.sh`) |
| `lowestENERGY` | the lowest-energy configurations | `ENERGIES` |
| `highestENERGY` | the highest-energy configurations | `ENERGIES` |
| `random` | a degeneracy-weighted sample, without repeats | `ENSEMBLE` |

Each file is read from the same directory as the `ENSEMBLE` being generated, so the answer always belongs to that ensemble — including when it lives in `nXX/random/`. Labels are case-insensitive and fail with a clear error rather than falling back if the file they need is absent. `random N` is useful when the ensemble is too large to compute in full and you want a representative subset to run. Each configuration is drawn **with probability proportional to its degeneracy**, because the rows of `ENSEMBLE` are symmetry-inequivalent configurations standing for `degen` microstates each: drawing the rows equiprobably would over-represent the rare ones, and a property averaged over such a subset would not estimate the ensemble average. Weighting this way makes the subset a fair sample of configuration space, so a plain mean over it is an unbiased estimate.

The N configurations are always **all different** — the draw is without replacement, which is required as well as desirable, since each selection becomes a `cNNN/` directory and a repeat would silently collapse two into one. The chosen indices are printed, so the same selection can be reproduced later with `sod_gener.sh -choose <those indices>`.

Note that `bestSQS N` is limited by how many rows `sqssod` wrote: `OUTSQS` lists the top `n_top_sqs` configurations (default 10), so asking for more is an error that tells you to raise `n_top_sqs` in `INSQS`, or set it to `0` to rank the whole ensemble.

To generate a different configuration, take the **Config** column of the row you want and pass it as `sod_gener.sh -choose <index>`. The first `OUTSQS` column is the rank and the second is the configuration index; they are rarely equal, so `-choose 1` almost never generates the best SQS — it quietly produces a valid but unremarkable configuration. That is the mistake `bestSQS` removes.

There is deliberately no `bestGQS` label: `gqssod` prints its ranking to the terminal only (`OUTGQS` holds thermal averages of cluster correlations, not a ranked configuration list), and it ranks once per temperature, so the label would not name a single structure without also naming a temperature.

With random sampling the result is the best SQS *found in the sample*, not provably the global optimum — enlarge the sample to improve it.

> **Note (why there is no directed search):** SOD selects the SQS from a pre-generated ensemble; it does not drive a configuration toward ideal randomness by simulated annealing or basin-hopping on the score `Q`. That matters less than it might seem. When the supercell admits full enumeration, ranking the whole ensemble is exhaustive, so the SQS found is the global optimum and no search could improve on it. When the supercell is too large to enumerate, it is large precisely because its configurational space is vast, and in such a cell even a single random configuration is a good representation of the disordered system: its correlation functions already sit close to the ideal random values. Picking the best of thousands of random configurations is then very likely to be sufficient. If the best `Q` in a sample still looks too high, enlarging the sample is the remedy.

### Input file: INSQS

The `INSQS` file specifies pair cutoffs and scoring parameters. It must be placed in the working directory (SODPROJECT) or in the specific `nXX/`/sample directory. Format:

```
# Maximum cluster order (2-6)
4

# Cutoff radii (Angstroms) for orders 2..MaxOrder
8.0 6.0 4.0

# Weights for orders 2..MaxOrder
1.0 1.0 1.0

# omega eps_tol parameters
10  1.0E-8

# n_top_sqs: number of top configurations listed in OUTSQS (0 = rank and list all)
10
```

**Parameter descriptions:**

- **MaxOrder**: accepted for backward compatibility. The generalized `sqssod` scorer currently uses pair correlations only, so order 2 controls the SQS score and entries for orders 3+ are ignored by `sqssod`.
- **Cutoff radii**: distance cutoffs in Ångströms. `sqssod` uses the order-2 cutoff as the pair cutoff. Both SQS and GQS use the shortest periodic distance between sites, including in rhombohedral, hexagonal and triclinic cells. Each pair of sites is counted through its nearest image; increasing the cutoff does not add further periodic images of that pair.
- **Weights**: order weights. `sqssod` uses the order-2 weight in the pair-family error normalization.
- **Scoring**: van de Walle matched-diameter scoring, `Q = -omega × L + Error`, where `Error` is the normalized mean absolute deviation of species-resolved pair probabilities from the target random probabilities.
- **omega**: Weight for the matched-diameter term.
- **eps_tol**: Tolerance for identifying matched correlations (|Δρ| ≈ 0).
- **n_top_sqs**: number of best-ranked configurations listed in `OUTSQS`. With `n_top_sqs = 0` the whole ensemble is sorted and listed. Optional line; if absent, defaults to 10.

### Running SQS

To run `sqssod` on a single composition (or all compositions):

```bash
# From SODPROJECT: process all nXX/ folders
sod_sqs.sh

# From a specific nXX/ folder: process only that composition
sod_sqs.sh
```

The script requires:
- `EQMATRIX` (from `sod_comb.sh`)
- `supercell.cif` (from `sod_comb.sh`)
- `INSOD` (configuration enumeration input)
- `INSQS` (SQS parameters, in SODPROJECT or in the nXX/ folder)
- `ENSEMBLE` (from `sod_comb.sh`)

For each composition, `sqssod` generates:
- **`OUTSQS`**: compact ranked list of the `n_top_sqs` best configurations (default 10; 0 = all) with matched distance, total error, score, and target-pair family errors.
- **`SQS_CORRELATIONS`**: detailed species-resolved pair-channel probabilities for the best-ranked configuration.

### Output file: OUTSQS

The `OUTSQS` file lists the `n_top_sqs` best-ranked configurations (default 10;
the full ensemble is scored but never sorted unless `n_top_sqs = 0`;
configurations with equal scores rank by configuration index). Header lines:

```
# SQS scoring results from sqssod
# ntarget=1 ndis=32 n_pair_orbits=5 n_channels=20
# Mode: species_resolved_pairs  omega= 1.000E+01  eps= 1.000E-06
# Target 1: sites=32 species= Mg=24( 0.75000) Ni=8( 0.25000)
# Top 10 of 8043 configurations (ascending Q; ties rank by configuration index)
# Rank  Config   Degen      L(A)          Error              Q E11
```

**Columns:**

| Column | Meaning |
|--------|---------|
| Rank | Ranking from best (1) to worst listed |
| Config | Configuration index from ENSEMBLE |
| Degen | Degeneracy of the configuration |
| L(A) | Matched diameter (Ångströms) |
| Error | Normalized mean absolute species-pair probability error |
| Q | van de Walle score, lower is better |
| E11, E12, E22, ... | Target-pair family errors; for example E12 is the target-1/target-2 cross-pair error |

**Interpretation:**

- **Rank 1** is the configuration closest to ideal random mixing (lowest Q value).
- **L value**: Matched diameter in Ångströms. Larger L means the configuration matches the target correlations through a longer-distance set of cluster shells.
- **Error**: Normalized mean absolute deviation after averaging channels within each pair orbit and pair-orbit families with equal target-family weight. Smaller is better.

`SQS_CORRELATIONS` contains the detailed channel table for the best configuration:

```
# Config Orbit Distance(A) Target_i Target_j Species_i Species_j P_cell P_random Delta
```

`P_random` is always target-specific: `x(target_i,species_i) * x(target_j,species_j)`.

### Running GQS (thermal averaging)

`gqssod` extends SQS to multiple temperatures by averaging pair correlations using Boltzmann statistics:

```bash
# From SODPROJECT: process all nXX/ folders
sod_gqs.sh

# From a specific nXX/ folder: process only that composition
sod_gqs.sh
```

The script automatically runs `sqssod` first if needed so the SQS companion output is present. `gqssod` then reads:
- `ENERGIES` (from `sod_gulp_ener.sh` or similar)
- `ENSEMBLE`
- `TEMPERATURES` (one temperature per line, in Kelvin)

It generates:
- **`OUTSQS`**: SQS results (from `sqssod`)
- **`OUTGQS`**: GQS results with thermal averages of pair correlations at each temperature
- **`wc_parameters.dat`**: Warren-Cowley SRO parameters for each symmetrically distinct pair type, at each temperature

### Output file: wc_parameters.dat

`wc_parameters.dat` reports the Warren-Cowley short-range order (SRO) parameter for each symmetrically distinct pair cluster type, thermally averaged over the ensemble using Boltzmann statistics. The Warren-Cowley parameter for pair shell n is:

```
α_n = (Π_n − (1−2x)²) / (4x(1−x))
```

where Π_n is the pair correlation and x is the substituted-species fraction. Interpretation:

- **α = 0**: ideal random mixing for that shell
- **α < 0**: preference for unlike neighbors (ordering tendency)
- **α > 0**: preference for like neighbors (clustering tendency)

The file lists one row per symmetrically distinct pair type, ordered by increasing characteristic distance. Example for Ni/Mg in MgO (x=0.25, N=32 sites, T=0/1000/1000000 K):

```
# Warren-Cowley SRO parameters from gqssod
# x =  0.25000   (1-2x)^2 =  0.25000   4x(1-x) =  0.75000
# alpha_n = (Pi_n - (1-2x)^2) / (4x(1-x))
# 5 symmetrically distinct pair types
#
# Columns: pair  char_dist(A)  n_inst  alpha(T_1) ... alpha(T_last)  alpha(T=inf)
# Temperatures (K):        0.0     1000.0  1000000.0        inf
    1    2.9840    192      0.0000     -0.0299     -0.0323     -0.0323
    2    4.2200     48     -0.3333     -0.0388     -0.0323     -0.0323
    3    5.1684    192      0.0000     -0.0315     -0.0323     -0.0323
    4    5.9680     48     -0.3333     -0.0377     -0.0323     -0.0323
    5    7.3093     16      1.0000     -0.0341     -0.0323     -0.0323
```

The `T=inf` column (last) is the equiprobable ensemble average. For a finite supercell of N sites it converges to −1/(N−1) rather than exactly 0, reflecting the well-known finite-size correction to the canonical WC parameters; for N=32 this is −1/31 ≈ −0.0323. As the supercell grows, this residual approaches zero.

### Example: example16

`examples/example16/` is the dedicated SQS/GQS reference example: 8 Ni substitutions (x=0.25) in 32 Mg sites of a 2×2×2 MgO rocksalt supercell (8043 inequivalent configurations). Pre-computed GULP energies and reference outputs (`n08/OUTSQS`, `n08/OUTGQS`, `n08/wc_parameters.dat`, `n08/thermodynamics.dat`) are provided. To reproduce:

```bash
cd examples/example16/
sod_sqs.sh n08        # score configurations → n08/OUTSQS
sod_gqs.sh n08        # thermal averaging  → n08/OUTGQS, n08/wc_parameters.dat
```

The `n08/wc_parameters.dat` above shows the ground-state (T=0 K) ordering: nearest-neighbor pairs (2.984 Å) have α=0 (random-like), second-neighbor pairs (4.220 Å) have α=−1/3 (strong unlike-neighbor preference), and the 7.309 Å shell has α=+1 (exclusively like-neighbor pairs). All shells converge to approximately zero at high temperature, consistent with the finite-size limit −1/31.

### Selecting a SQS

1. **Lowest Q**: Configurations ranked near 0 are closest to the target correlations under the weighted van de Walle score.
2. **Consider degeneracy**: High-degeneracy configurations may be preferred (more likely to occur naturally under equilibration).
3. **Supercell size**: Larger supercells allow better SQS; for small cells, no configuration may achieve π = target exactly.

<a id="constrained-periodic-motif-expansion-cpme-and-monte-carlo-mc"></a>

## Monte Carlo (MC)

### Choosing a Hamiltonian

SOD runs finite-temperature Metropolis Monte Carlo with either CPME or CE.
In `INMC`, put the Hamiltonian line immediately after the seven standard
data values (after the random seed). The examples below show the full input
for each option.

| Hamiltonian | Line in `INMC` | Model inputs |
|---|---|---|
| [Constrained Periodic Motif Expansion (CPME)](#constrained-periodic-motif-expansion-cpme) | `hamiltonian CPME` | Energies at the low substitution levels. High-side reference energies and target-level calibration are optional. |
| [Cluster Expansion (CE)](#cluster-expansion-ce) | `hamiltonian CE` | A fitted `ce.model` for one binary substitution target. Use `sod_cefit.sh` to fit it from configuration energies. |

An `INMC` with just the seven standard data values selects CPME for
compatibility with existing projects. Use the explicit Hamiltonian line
when adding options below it.

For either Hamiltonian, put the requested temperatures in `TEMPERATURES`,
one per line in kelvin, and run `sod_mc.sh` from SODPROJECT. Run
`sod_mcstat.sh` from the target composition directory for thermodynamic
integration. If that directory contains outputs from both Hamiltonians,
select them with `-hamiltonian CPME` or `-hamiltonian CE`. The fixed-temperature
CE coupling ladder uses `-hamiltonian CE_LAMBDA`.

For uniform random sampling without a Hamiltonian, use `sod_random.sh`.

### Constrained Periodic Motif Expansion (CPME)

The Constrained Periodic Motif Expansion (CPME) fits an effective Hamiltonian from reference
energies at low substitution levels (`n00`–`n04`) and, optionally, symmetric
high-substitution levels (`nM`–`n(M-4)`). It can evaluate all configurations at
a target composition or drive MC sampling when enumeration is too large.

CPME has three output variants:

| Variant | Meaning |
|---------|---------|
| `CPME0` | Low-side expansion only |
| `CPME1` | High-side, or hole, expansion only |
| `CPMEh` | Weighted hybrid of `CPME0` and `CPME1` |

**CPMEh weighting.** `CPMEh` combines the two end-based energies using a
piecewise power-law scheme. Near the ends of the composition range — within
`p/N` of either end, where `p = CPMEorder` and `N` is the number of
substitutable sites — the corresponding end-member CPME is used with full
weight. In the central region the blend is:

```
w₀ = exp(η)·(1−u)^α / [exp(η)·(1−u)^α + u^α]
wN = 1 − w₀
```

where `u = (x − x_ref) / (1 − 2·x_ref)` is the rescaled composition.
`alpha` (α, default 2.0, must be > 1 for smooth derivatives) controls
sharpness; `eta` (η, default 0.0) shifts the crossover: `eta > 0` keeps the
low-end CPME dominant longer, `eta < 0` does the same for the high-end CPME.

#### CPME Workflow

CPME building proceeds in two phases:

**Phase 1 — Referencing** fits the motif interaction terms V from DFT at boundary
concentrations (very low and/or very high substitution) and produces initial energy
predictions for the target level:

1. Run `sod_comb.sh` to generate `EQMATRIX` and the required `nXX/ENSEMBLE` files.
2. Run DFT for the low-side reference levels (`n00`–`n04`) and, for CPMEh, the
   symmetric high-side levels. Place energies in `nXX/ENERGIES` (two-column format
   `m  E_nm`).
3. Run `sod_cpme.sh` (no `cpme.model` needed).

Outputs written to the target folder:

| File | Contents |
|------|----------|
| `nXX/CPME0/ENERGIES` | Low-side predictions |
| `nXX/CPME1/ENERGIES` | High-side predictions, when available |
| `nXX/CPMEh/ENERGIES` | Hybrid predictions, when available |
| `cpme.model.tmp` | Suggested control file with bisection-selected `calib_config_list` |
| `nXX/cpme.model` | Copy of the `cpme.model` file used for this run, when present |

**Phase 2 — Calibrating** (optional) fits the epsilon correction terms ε from a small
set of DFT calculations at the target concentration, improving the Hamiltonian accuracy:

1. Run `sod_gener.sh -choose <list>` for the indices in `calib_config_list` from
   `cpme.model.tmp`. Compute their DFT energies and add them to `nXX/ENERGIES`.
2. Rename `cpme.model.tmp` → `cpme.model`, then re-run `sod_cpme.sh`.

After Phase 2, `cpme.model.tmp` is rewritten with the fitted epsilon values
(`n_calib=0`) and can be renamed to `cpme.model` for subsequent runs without re-fitting.

#### cpme.model Format

SOD stops if it cannot parse the model controls or encounters non-finite
scale factors or hybrid parameters. CPME1 requires high-side reference data
for the fully substituted cell and at least the one-hole level.

Top-level `cpme.model` selects the Hamiltonian variant and calibration policy for
the target level specified in `INSOD`. Blank lines and `#` comment lines are
ignored. When present, SOD copies this file to `nXX/cpme.model` as a record of the
control data used for that target:

```text
# CPME Hamiltonian: 0 (CPME0 low-side); 1 (CPME1 high-side); 2 (CPMEh hybrid)
2

# CPMEorder cap (2, 3, or 4)
3

# n_calib: 0 no calibration (manual epsilons); 1..9 number of configurations for calibration
9

# calib_config_list: configuration indices; only first n_calib used
25 3 20 34 8 33 12 17 7

# epsilon_low (epsilon_0 ... epsilon_CPMEorder)
0.0 1.0 1.0 1.0

# epsilon_high (epsilon_N ... epsilon_{N-CPMEorder})
0.0 1.0 1.0 1.0

# CPMEh_alpha (>1.0 for smooth blending, default 2.0) and CPMEh_eta (default 0.0; >0 favours low-end, <0 favours high-end)
2.0  0.0
```

The calibrated Hamiltonian is:

```
E(c) = V0 + ε₀ + ε₁·T₁(c) + ε₂·T₂(c) + ... + εK·TK(c)
```

where `ε₀` is an additive energy offset in eV (default 0.0) and `ε₁`–`εK` are
multiplicative scale factors for the motif contributions (default 1.0).

`n_calib` controls calibration:

- `0`: no calibration; `epsilon`, `alpha`, and `eta` are read directly from `cpme.model`.
- `1`–`9`: fit `epsilon` from the first `n_calib` entries in `calib_config_list` using
  `nXX/ENERGIES`. `alpha` and `eta` are always taken from `cpme.model` (not fitted).
  When `n_calib` < CPMEorder+1, higher-order epsilons are taken from `cpme.model`
  and only the lower-order ones are fitted.

After a successful calibration run (Phase 2), `cpme.model.tmp` is rewritten with the
fitted epsilon values and `n_calib=0`. Rename it to `cpme.model` to lock in those
parameters for subsequent runs without re-fitting.

The score reported after fitting is **leave-one-out cross-validation (LOO-CV) RMSE**
when `n_calib - 1 > CPMEorder` (each fold stays determined), falling back to
in-sample RMSE otherwise. The output label reads `-> LOO-CV X eV` or `-> X eV`
to make the method visible.

#### CPME Monte Carlo workflow

Set `hamiltonian CPME` after the seven standard `INMC` data values.
CPME counts production samples and equilibration trials and runs a
separate Metropolis chain for each temperature in `TEMPERATURES`.

```text
# Symmetry reduction (0 = off, 1 = on)
1
# Production steps
24000
# Starting configuration ('random' or space-separated site indices)
random
# Write trace (0 = off, 1 = write MCTRACE)
0
# Equilibration steps (Metropolis only)
2400
# Restart probability (Metropolis only)
0.01
# Random seed (-1 = system clock, >0 = fixed integer)
12345
hamiltonian CPME
```

Run MC from the SODPROJECT:

```bash
sod_mc.sh
```

Each Metropolis step swaps one occupied site for one hole, so `mcsod` updates the CPME energy incrementally (only the cluster terms touching the swapped sites change) rather than recomputing the whole expansion; results are numerically equivalent to a full recompute and the speedup grows with cell size and expansion order. The swap also draws its added site directly from a maintained list of holes (O(1)) rather than by rejection sampling, which keeps the move cheap at any cell size and filling fraction.

MC output follows a *sampling method first, Hamiltonian variant second* layout:

| File | Contents |
|------|----------|
| `nXX/MCT_TTTK/CPMEx/ENSEMBLE`, `ENERGIES`, `OUTMC` | Metropolis output at integer-labelled temperature `TTT` K (walk is Hamiltonian-driven, so ENSEMBLE+ENERGIES sit under `CPMEx`) |
| `nXX/MCT_TTTK/CPMEx/MCTRACE` | Optional trace when `write_trace=1` |
| `nXX/MCT_TTTK/CPMEx/INMC` | Copy of the MC input used for the run |

Run MC thermodynamics from the target-level directory:

```bash
cd n12
sod_mcstat.sh -hamiltonian CPME
```

List one positive temperature in kelvin per line in `../TEMPERATURES`.
Blank lines and `#` comments are allowed. Temperatures must have distinct
integer parts because these determine the `MCT_*K` directory names.
Sampling runs from cold to hot with a fresh starting configuration at each
temperature and a single random stream for the ladder. The first production
sample is the state after equilibration, so acceptance counts exclude it.

For integration, provide at least two temperatures. `sod_mcstat.sh` uses
the variant in `../cpme.model` or the sole available variant when that
file is absent. Keep `OUTMC`, `ENSEMBLE` and `ENERGIES` together.
The program checks the temperatures, visit counts, file fingerprints
and fitted Hamiltonian across the ladder. Rerun `sod_mc.sh` for older
outputs that lack these records.

`thermodynamics.dat` reports U, F and S per supercell. The infinite-temperature
energy averages each motif over all occupations at fixed composition.
Integration uses local quadratics in inverse temperature.
`thermodynamics_cpme.dat` gives the trapezoid F, quadratic minus trapezoid F,
and estimated standard errors for U, F and S. Check the difference by refining
the temperature grid. The errors propagate eight-block energy estimates
assuming independent chains and exclude integration and equilibration errors.
Runs shorter than 32 samples give `NA` for unavailable errors.

#### Example: example15

`examples/example15/` demonstrates CPME+MC for Si/Ge substitution in α-quartz.
The committed regression references compare `n12/CPMEh/ENERGIES` (cpmesod
enumeration energies) and `n12/MCT_300K/CPMEh/OUTMC` (Metropolis MC output).

### Cluster Expansion (CE)

#### Fitting a binary cluster expansion

From SODPROJECT or a composition directory, run `sod_cefit.sh scan` to match
configuration energies in sparse `ENERGIES` files to occupations in `ENSEMBLE`.
Use `sod_cefit.sh scan -configs CONFSELECT` to check a specific selection.
The report includes labelled counts and lists requested configurations without
energies. The scan runs with standard Python and reads energies in total eV.
It supports one binary substitution target.

To inspect the cluster basis, put an `INCE` file in the project or composition
directory, or pass its path with `-ince`. Give the maximum cluster order (2–6)
on the first data line and one cutoff in Å per line for orders 2 through that
maximum. Start comments with `#`. The scan lists parent orbit IDs and
multiplicities. The compiled batch wrapper `sod_cefeatures.sh` supplies integer
cluster sums to `pysod.cefit.evaluate_features`.

Once the basis and labels are ready, install NumPy with the optional `[ce]`
extra and run:

```bash
sod_cefit.sh crossval -folds 5
sod_cefit.sh train
```

Both commands accept `-configs CONFSELECT`. Cross-validation reports a
held-out prediction for each configuration. The final fit uses all selected
observations and writes `ce.model` at the project or composition level after
verifying its energies with the compiled reader. Find the reports and keyed
predictions under `cefit/crossval/` and `cefit/train/`. Identical calls reuse
complete results. Use `-force` to replace an earlier fit.

Use `-offsets per-level` when only within-composition energy differences
are meaningful. These models export the interaction energy, with zero constant
and point coefficients. Use `-weights uncertainty` to fit against positive
total-energy uncertainties supplied as `configuration_id sigma_eV` rows in
each level's `ERRORS` file.

##### Fit options and diagnostics

Without `-configs`, fitting uses every configuration with a matching energy
in the requested scope. From SODPROJECT it pools the levels. From `nXX/` it
uses that composition alone. A configuration explicitly selected in
`CONFSELECT` must have an energy for `crossval` or `train` to proceed.
The default is `-offsets absolute -weights uniform`, which assumes all
energies share a reference and weights each per-parent-cell residual equally.

Cross-validation defaults to five folds and seed zero. Use `-folds K` and
`-seed N` to change them. Folds spread the energies within each composition
across the held-out sets. If a fit or a training fold cannot resolve all the
requested interactions, the command identifies the unresolved combinations
and stops. Consider adding configurations or reducing the basis. For numerical
diagnostics, `-rcond VALUE` sets the relative singular-value threshold
(`0 < VALUE < 1`). If omitted it is set from floating-point precision and
the matrix dimensions.

The optional `cefit_settings.yaml` sets CLI defaults. A composition-level
copy takes priority when run in that level. Command-line options override the
file, and a `configs` path in YAML is relative to the settings file.
Reading this file requires PyYAML. You can omit the file and pass options
on the command line.

```yaml
data:
  configs: CONFSELECT
fit:
  offsets: absolute
  weights: uniform
validation:
  folds: 5
  seed: 0
```

Each run writes `OUTCEFIT`, `predictions.tsv`, and `manifest.json`. Fit
errors are in meV per parent cell. The manifest records the input signature
and coefficients, and the cross-validation table identifies the held-out
fold for every prediction.


<a id="running-monte-carlo-with-the-fitted-model"></a>

#### CE Monte Carlo workflow

Run `sod_mc.sh` from SODPROJECT. It uses `ce.model` from the target level
when present and otherwise uses the project copy. Use `-model FILE` to
select a different model. The target substitution count comes from INSOD.

Use the seven standard `INMC` data values, followed by `hamiltonian CE` and an
optional `mc_cell na nb nc` line. CE requires zero for symmetry reduction
and restart probability. Its production and equilibration lengths are in
sweeps. For example:

```text
# symmetry reduction off
0
# production sweeps per temperature
5000
# initial configuration for the hottest temperature
random
# set to 1 for a streamed MCTRACE
0
# equilibration sweeps per temperature
500
# restart probability
0
# fixed random seed
4242
hamiltonian CE
mc_cell 6 6 6
```

With just two active sites each trial has a 50% chance of staying put
to avoid alternating between states in lockstep.
One sweep attempts one swap per active site, except at pure compositions
where no swaps are possible. Explicit starting indices use the usual global
SOD atom numbering for the MC cell. With `mc_cell` omitted the run uses the
INSOD repeats. With a different cell the run rounds to the nearest integer
substitution count at the requested composition and reports the actual x.
The cell must be large enough to represent every fitted cluster.

The temperatures in `TEMPERATURES` are run from hottest to coldest, with each
temperature starting from the previous final configuration. CE runs with
compiled SOD and the fitted model. It needs no Python, EQMATRIX or CPME
reference energies. Results go in `nXX/MCT_TTTK/CE/OUTMC`. With fixed
ECIs, the summary contains mean energy, its block standard error, heat capacity, acceptance,
the exact finite-cell random energy and the maximum drift in the incremental
energy. Energies are total eV unless labelled per active site or per parent
cell. Heat capacity is in eV/K. With tracing enabled, `MCTRACE` records the
phase, sweep, total energy and accepted swaps. Each temperature directory
has an integer-K label. The sampler rejects temperatures that would share
a directory. `sod_mcstat.sh` can integrate the
CE temperature ladder as described below.

##### Temperature-dependent interactions

To use temperature-dependent ECIs, place a file with the suffix `.dT`
beside the model selected by `sod_mc.sh`. For example, the sidecar for
`n02/ce.model` is `n02/ce.model.dT`, and the sidecar for
`-model models/oxide.model` is `models/oxide.model.dT`. Use one
`orbit_id slope` row per fitted orbit whose ECI depends on temperature.
Copy the orbit IDs from the model. Blank lines and `#` comments are allowed.
Duplicate or unknown IDs and nonfinite slopes are rejected.

The coefficient at temperature T is J(T) = J(0) + T × slope, with T in K
and the slope in eV per cluster instance per K. Omitted slopes are zero.
The constant and point terms stay fixed. The sampler keeps the previous
configuration and recomputes its energy and the exact random reference
with the effective ECIs at the new temperature.

`OUTMC` records the sidecar path and fingerprint, the slope convention
and the effective ECIs. With any nonzero slope, the energy means, random
reference, variance and block error have the `effective_` prefix.
`effective_fluctuation_eV_per_K` is the energy variance divided by kBT².
Physical entropy and heat capacity require accounting for the temperature
derivatives of the Hamiltonian. `sod_mcstat.sh` accepts fixed ECIs,
including an all-zero slope file.

##### Try it with example15

In a scratch copy of `examples/example15`, put `2` on the first line of
`INCE` and `3.3` on the second. This selects pair clusters up to 3.3 Å.
Run `sod_cefit.sh crossval -folds 5` and `sod_cefit.sh train` using the
included reference energies. Then use the CE `INMC` above, set
`TEMPERATURES` to 300 and 900 K on separate lines, and run `sod_mc.sh`.
This exercises the commands end to end with a small pair basis.

#### CE production snapshots

To save CE production configurations, add `snapshots N`, where N is a
positive interval in sweeps. With a shorter production run, it saves the
final production state. Under each temperature's `CE/` directory,
`SNAPSHOTS` uses the Metropolis ENSEMBLE format. Each sampled visit has
weight one, including repeated states. `mc_supercell.cif` describes the
MC cell in the same global atom order, including spectator sites.
Molecule placeholders remain single sites, as in SOD's `supercell.cif`.
Use the snapshot cell geometry for analysis when `mc_cell` differs from
INSOD. Set `snapshots` to the same interval as `n_meas` to replay a
[local probe histogram](#local-probe-environments) from the same configurations.

#### Integrating CE Monte Carlo free energies

For a temperature ladder with fixed CE interactions, run
`sod_mcstat.sh -hamiltonian CE` from the target level directory after sampling at
two or more temperatures. The temperatures come from the project-level
`TEMPERATURES` file. Each requested CE output must have the same model
fingerprint, repeat cell, composition and exact random reference. Older CE
summaries without the fingerprint require a new sampling run.

The compiled calculation integrates the mean energy minus the exact
finite-cell random energy as a function of β = 1/(kBT). The integrand at
β = 0 is exactly zero. The output file `thermodynamics_ce.dat` reports
results per parent cell:

| Columns | Meaning |
|---|---|
| T_K | Sampling temperature in K |
| U_eV, E_rand_eV | Sampled mean and exact random energy |
| dE_eV, dF_eV, dS_eV_per_K | SRO energy, free energy and entropy relative to the random ensemble at the same finite-cell composition |
| sem_dE_eV, sem_dF_eV, sem_dS_eV_per_K | Block standard errors propagated through the integration weights |
| dF_trap_eV, dF_quadrature_eV | Trapezoid free energy and the local-quadratic result minus the trapezoid result |

The error propagation assumes independent temperature estimates. Correlations
between temperatures in a warm-start ladder are unavailable. Missing block
errors are reported as `NA` where they affect a result. The first-interval
β·|ΔE| in the header uses the total MC-cell energy. Together with the
quadrature difference it can flag an under-resolved ladder. Use a grid
approximately uniform in β, and compare with a finer grid when the
quadrature difference matters.

##### Coupling integration at a fixed temperature

To obtain the CE short-range-order free energy at one temperature, put
that temperature in `TEMPERATURES` and add `lambda_ladder 16` to the CE
`INMC`. Replace 16 with the number of intervals K. Run `sod_mc.sh` from
SODPROJECT and then run `sod_mcstat.sh` from the target `nXX/` folder. If
temperature-ladder outputs are also present, select the coupling run with
`sod_mcstat.sh -hamiltonian CE_LAMBDA`.

Use `SOD_MC_JOBS=4 sod_mc.sh` to sample up to four λ points concurrently.
In this mode every point starts from the configuration specified in `INMC`
and runs its own equilibration. For a random start, each point draws its
own starting configuration. Check equilibration at the strongest
coupling when choosing the sweep count. A fixed positive seed defines a
reproducible stream for each point, independent of worker count among
parallel runs. The default one-worker mode uses warm starts. The complete
ladder summary is published after all points finish successfully.

Let V(T) be the sum of order-two and higher interactions using the ECIs at
the target temperature, including any `.dT` slopes. The constant and point
terms cancel at fixed composition. The sampler applies λ to V(T), with
λ = k/K for k = 1 to K. In serial, each point starts from the preceding
configuration. The sampler measures the unscaled V(T), which is the derivative with
respect to λ. At λ = 0 the mean is the exact finite-cell random value
V_rand(T), so that point needs no sampling. The integral of ⟨V(T)⟩_λ −
V_rand(T) from λ = 0 to 1 gives the SRO free energy relative to the random
ensemble at the same composition.

The completed ladder is in `nXX/MCT_TTTK/CE_lambda/OUTMC`. Its `point` rows
give the index, λ, mean derivative and block standard error in total
supercell eV. The recorded `point_directory` contains the per-point
`LAMBDA_k/` folders, including any traces or snapshots requested in
`INMC`. A coupling trace reports the unscaled derivative.

`thermodynamics_ce_lambda.dat` reports V at λ = 1, the exact random
reference, their difference, and the SRO free energy in eV per parent cell.
It includes propagated block standard errors assuming independent point
estimates, and the composite Simpson result minus the trapezoid result
as a quadrature check. With one interval it uses the trapezoid alone. Missing
errors and an unavailable quadrature comparison are shown as `NA`.

#### Canonical CE heat-capacity peaks by cell size

For an initial estimate of where the finite-cell heat capacity peaks, add
`critical_scan` to `INMC` after `hamiltonian CE`. Use a random start and a
model with fixed ECIs. List at least two repeat triples in a project-level
`CE_CELLS` file, one space-separated `na nb nc` per line. For example:

```text
4 4 4
6 6 6
8 8 8
```

Each cell must represent every fitted cluster and the exact mixed
composition in INSOD. `CE_CELLS` supplies the repeats for this mode, so omit
`mc_cell` and `lambda_ladder` from `INMC`. Put at least three temperatures
in `TEMPERATURES` to sample both sides of the expected maximum, then run
`sod_mc.sh` from SODPROJECT. Each cell starts its own ladder at the hottest
temperature. Its outputs are in `nXX/MCT_TTTK/CE_cells/NAxNBxNC/`.

To run cell sizes concurrently, use `SOD_MC_JOBS=4 sod_mc.sh` from
SODPROJECT. The number sets the maximum concurrent cells and defaults to
one. Each cell still runs its temperature ladder in sequence and starts
each colder point from the preceding configuration. With a fixed seed,
the serial and parallel scans produce the same files. With seed `-1`,
parallel workers seed their generators from operating-system entropy.

Run `sod_mcstat.sh -critical` from the composition directory. It checks
that all requested outputs use the same model and composition and writes
`critical_ce.dat`, one row per cell. Each row reports the sampled maximum
heat capacity in eV/K per parent cell. For a unique interior maximum it also
reports the adjacent sampled temperatures and the vertex of the local
three-point quadratic. An `edge` maximum or a `tied` maximum has no
interpolated temperature. The adjacent temperatures describe grid
resolution. Use compatible shapes, a finer temperature grid near the peak,
and repeated sampling when assessing how the peak shifts with cell size.
Each reported temperature is a finite-cell estimate.

### Observables for CPME and CE

#### Warren–Cowley parameters from Monte Carlo

CE runs measure the fitted pair and higher-order cluster correlations during
production. To measure extra pair orbits, append a line such as
`observe_cutoffs 8.0` to INMC after `hamiltonian CE`. The cutoff is in Å,
and the CE repeat cell must be wide enough for those orbits as well as the
fitted ones. For CPME, append `hamiltonian CPME` and `observe_cutoffs CUTOFF`
to enable pair measurements in its finite supercell. In either mode,
`n_meas 10` is the default interval and an optional `n_meas N` line changes
it. The interval is in sweeps. For CPME, each sweep is one trial per active
site, while its production length is still specified in trial steps.

`OUTMC` reports the number of observations, stride (sweeps for CE and
steps for CPME), and number and length of complete blocks. The
`correlation` records list orbit ID, order, multiplicity, diameter in Å,
mean, block standard error, exact finite-cell random correlation and
a flag for membership of the CE model. CE multiplicities are per parent
cell. CPME multiplicities count instances in the finite supercell, and
the CE model flag is zero. The `warren_cowley` records list pair-orbit ID,
α and its block standard error. Positive α denotes like-ion clustering.
For a random mixed finite cell with N sites, standard α tends to
−1/(N−1). At pure compositions α is undefined. Unavailable values are
reported as `NA`.

For a saved CPME run, go to a concrete sample directory such as
`n12/MCT_300K/CPMEh/` and run `sod_mcobs.sh 300 3.3`, giving the sampling
temperature in K and the desired pair cutoff in Å. It writes `OUTOBS` from
the `ENSEMBLE` visit counts and the project geometry. Visit counts already
reflect the Boltzmann sampling. The visit histogram lacks time ordering, so
the replay reports means with no block error estimate.

<a id="local-probe-environments-and-ce-snapshots"></a>

#### Local probe environments

To count the substituted neighbours around a non-active parent species,
add `environment SYMBOL CUTOFF` to INMC after the Hamiltonian line.
For example, `environment Pb 3.5` measures the number of Br neighbours
around each Pb in the halide perovskite. The cutoff is in Å. Use separate
lines to request multiple probes or cutoffs. This works for CE and CPME
and uses their usual `n_meas` production interval. All sites of a probe
species must have the same number of active neighbours for the requested
cutoff. The cutoff must be shorter than half the simulation cell's
smallest perpendicular width.

For each environment request, `OUTMC` lists the coordination number and
probe count, followed by `env_hist` rows for zero through that many
substitutions. Each row gives the observed fraction, its block standard
error, and the exact finite-cell random fraction. The fractions sum to
one. The error estimate uses blocks of configurations, with the probes
averaged within each configuration.

## Examples

The **example01/\*** series all use the same physical system — Ni/Mg substitutions in a 2×2×2 supercell of rocksalt MgO (space group Fm-3m) — and illustrate input generation for six different calculators using the same INSOD file (differing only in FILER):

- **example01/FILER0_mace**: Same system, nsubs=4. Plain CIF output (FILER=0), one `configuration.cif` per `cYY/` folder, which is what the MACE calculator reads. This is the reference workload for `sod_mace_run.sh`: 71 inequivalent configurations of 64 atoms, evaluated or relaxed on the GPU in a single command. No `ENERGIES` file is committed, since reference values would pin the example to one model version, GPU and float32 precision — regenerate them with `sod_mace_run.sh`. See [pysod/README.md](pysod/README.md).

- **example01/FILER1_gulp**: Ni/Mg substitutions in a 2×2×2 MgO rocksalt supercell (32 Mg sites), nsubs=4. GULP (FILER=1) with `catlow.lib` (Buckingham potentials, core-shell model for Ni and O). Demonstrates the `library` directive and `sod_type_map` (SOD species `O` maps to GULP type `O2`).

- **example01/FILER2_lammps**: Same system, nsubs=4. LAMMPS (FILER=2). Demonstrates `template_in.lammps` with `sod_type_map` lines and core-shell representation in the generated `conf.data`.

- **example01/FILER11_vasp**: Same system, nsubs=4. VASP (FILER=11). SOD generates `POSCAR` into each `cYY/` folder; the user must supply `INCAR`, `KPOINTS` and `POTCAR`.

- **example01/FILER12_castep**: Same system, nsubs=4. CASTEP (FILER=12). Demonstrates `template_castep.cell`; the user must supply the `.param` file.

- **example01/FILER13_qe**: Same system, nsubs=4. Quantum ESPRESSO (FILER=13). Demonstrates `template_pw.in`; replace `Ni.upf`, `Mg.upf`, `O.upf` with your pseudopotential files before running.

- **example02**: Al/Fe substitution in magnetite Fe₃O₄ (1×1×1 cubic spinel unit cell, space group Fd-3m). Al substitutions from 0 to 16 across 24 mixed Fe sites (8 tetrahedral + 16 octahedral) are enumerated (FILER=0), and every level's ENSEMBLE is committed — from `n04` (97 inequivalent configurations of 10626) to `n16` (4222 of 735471). The two structurally distinct Fe environments make this a non-trivial site-disorder problem, and the one in this repository where the average structure says more than the composition. **`cation_inversion.ipynb`** is the worked notebook, on `n16` = Fe₈Al₁₆O₃₂ = eight formula units of FeAl₂O₄: it computes the equilibrium cation distribution between the tetrahedral 8a and octahedral 16d sublattices as a function of temperature — the spinel inversion parameter — from MACE energies for all 4222 configurations, which are committed in `n16/ENERGIES`. See `examples/example02/README`.

- **example03**: Fe/Sb disorder in a 2×2×2 supercell of rutile FeSbO₄ (space group P4₂/mnm). 8 M(IV) sites replaced by equal numbers of Fe(III) and Sb(V) give 180 inequivalent configurations out of 12870 total (FILER=-1; no calculation input files generated). The ENSEMBLE is pre-computed in `n08/`. See [Grau-Crespo et al., Chemistry of Materials (2004)](https://pubs.acs.org/doi/abs/10.1021/cm035271y).

- **example04**: Al/Fe substitution in a 2×2×2 supercell of LaFeO₃ perovskite (cubic approximation, space group Pm-3m). All nine compositions are enumerated (`nsubs = 0:8`, FILER=0), from pure LaFeO₃ to pure LaAlO₃: 22 inequivalent configurations standing for all 2⁸ = 256 arrangements. Energies come from MACE with atoms and cell relaxed (`sod_mace_run.sh -relax -relaxcell`) and are committed, so the example is usable without the machine-learning stack. **`mixing_enthalpy.ipynb`** is the worked notebook: enumerate, compute, average over the canonical ensemble and plot the enthalpy of mixing against composition, driving every step from Python through `pysod`. `x250` is the grand-canonical counterpart at x=0.25. See `examples/example04/README`.

- **example05**: Zr/Sn substitution in the La₂Sn₂O₇–La₂Zr₂O₇ solid solution (pyrochlore, space group Fd-3m). INSOD enumerates all compositions (nsubs=0:16, FILER=-1), spanning pure La₂Sn₂O₇ (n00) to pure La₂Zr₂O₇ (n16). Pre-computed DFT results (ENERGIES, DATA, SPECTRA) across all n00–n16 are provided to demonstrate canonical and grand-canonical averaging of ¹¹⁹Sn NMR spectra with stress-volume correction (see `x250` and `x750`).
See [Grau-Crespo et al. Chemical Science Chemical Science 16 (2025) 19357-19369](https://doi.org/10.1039/D5SC04550A)

- **example06**: Li/Mg substitution coupled with an H vacancy in a 3×3×3 supercell of rutile MgH₂ (space group P4₂/mnm, #136). The charge-neutral defect pair — Li⁺ on an Mg²⁺ site plus one H⁻ vacancy — is enumerated as a **multi-target** substitution: `sptarget: 1 2` with `nsubs` = 1 (Li) on line 1 and 1 (%H vacancy) on line 2. The 3×3×3 supercell contains 54 Mg and 108 H sites, giving 5832 total Li–vacancy arrangements of which **24 are inequivalent** under the full tetragonal symmetry (level `n001_001/`). VASP input files (FILER=11) are generated; the user must supply `INCAR`, `KPOINTS` and `POTCAR`. See: [Smith et al. Phys. Rev. B 82, 134109 (2010)](https://doi.org/10.1103/PhysRevB.82.134109).

- **example07**: Fe vacancies in maghemite (γ-Fe₂O₃) starting from the P4₃32 cubic structure (space group 212, a=8.344 Å). A 1×1×3 supercell has 12 vacant Fe sites; SOD fills 4 of them with Fe, leaving 8 vacancies to reach the γ-Fe₂O₃ stoichiometry. 29 inequivalent configurations out of C(12,4)=495. Demonstrates the `%NAME` vacancy syntax (`%Fe` in `newsymbol`). GULP input files (FILER=1) generated using the Catlow library (`catlow.lib`). See [Grau-Crespo et al. Journal of Physics: Condensed Matter 22 (2010), 255401](http://dx.doi.org/10.1088/0953-8984/22/25/255401)

- **example08**: Methylammonium (MA = CH₃NH₃⁺) substitution in a 4×4×4 supercell of cubic CsPbI₃ perovskite (Pm-3m, 320 atoms). 2 of the 64 Cs A-sites are replaced by MA molecules, yielding 9 inequivalent configurations. Demonstrates the `@NAME` molecule syntax (`@MA` in `newsymbol`) with `MA.xyz` geometry. LAMMPS data files (FILER=2) are generated; each `conf.data` has 334 atoms (62 Cs + 64 Pb + 192 I + 2 C + 2 N + 12 H).

- **example09**: Simultaneous Mg/La substitution (2 sites) and O vacancy (1 site) in a 2×2×2 supercell of LaFeO₃ perovskite — a **multi-target** example. Two target sites are specified (`sptarget: 1 3`), with `nsubs` given as `2` (line 1) and `1` (line 2). Configurations are enumerated jointly under the full crystal symmetry and written to `n02_01/`. FILER=-1.

- **example10**: Ti₅₀Zr₂₅Nb₂₅ (Ti₂ZrNb) alloy with biomedical interest — a **multi-nary** example. Two species, Zr (4 atoms) and Nb (4 atoms), substitute Ti in a 2×2×2 supercell of the BCC structure (16 atoms total). No output files are requested (FILER=-1).

- **example11**: Equimolar NiCoFeCr Cantor subsystem alloy in a 2×2×2 supercell of the FCC primitive cell (8 atoms total, 2 of each species) — a **multi-nary** example with three new species. The FCC primitive cell (a=b=c=2.491 Å, α=β=γ=60°) is used with operators from `225_primitive.sgo`. `nsubs: 2 2 2` places 2 Co, 2 Fe and 2 Cr on Ni sites, leaving 2 Ni. Out of 2520 total arrangements (8!/(2!2!2!2!)), 23 are inequivalent under the full FCC symmetry. GULP input files (FILER=1) are generated using an OpenKIM EAM potential (`kim_model` directive).

- **example12**: Complex perovskite La<sub>0.75</sub>Sr<sub>0.25</sub>Mn<sub>0.25</sub>Fe<sub>0.75</sub>O<sub>3</sub> in a 2×2×2 supercell (space group Pm-3m) — a **multi-target** example. Two target sites are substituted simultaneously: 2 Sr replace La on 8 La-sites (binary, site 1) and 2 Mn replace Fe on 8 Fe-sites (binary, site 2). `nsubs` given as `2` (line 1) and `2` (line 2). Out of 784 total joint arrangements, 13 are inequivalent under the full cubic symmetry. Includes a multi-target SQS reference (`n02_02/OUTSQS`) using species-resolved La/Sr, Fe/Mn, and La-site/Fe-site pair probabilities; the best SQS is configuration 1. FILER=-1.

- **example13**: La<sub>1−x</sub>Sr<sub>x</sub>Fe<sub>1−y</sub>Mn<sub>y</sub>O<sub>3−z</sub> in a 2×2×2 supercell (space group Pm-3m) — a **multi-target** example with three target sites. One Sr replaces La (8 La-sites), one Mn replaces Fe (8 Fe-sites), and one O vacancy is created (24 O-sites), all enumerated simultaneously. `sptarget: 1 2 3`, `nsubs` on three lines: `1`, `1`, `1`. Vacancy on the O site uses the `%O` syntax. 6 inequivalent configurations from 1536 total. FILER=-1.

- **example14**: La<sub>1−x−y</sub>Sr<sub>x</sub>Ba<sub>y</sub>Mn<sub>u</sub>Fe<sub>1−u</sub>O<sub>3</sub> in a 2×2×2 supercell (space group Pm-3m) — the first **multi-target multi-nary** example, combining multi-target and multi-nary substitution. Target 1 (La site, 8 atoms): ternary disorder with 1 Sr + 1 Ba (2 new species). Target 2 (Fe site, 8 atoms): binary disorder with 1 Mn. `nsubs` on two lines: `1 1` (line 1) and `1` (line 2). 3 inequivalent configurations from 448 total. FILER=-1.

- **example15**: Si/Ge substitution in α-quartz (2×2×2 supercell, 24 Si sites) - demonstrates Monte Carlo (MC) with Constrained Periodic Motif Expansion (CPME) Hamiltonian. 

- **example16**: Ni/Mg substitution in MgO rocksalt (2×2×2 supercell, 32 Mg sites, 8 substitutions) — a **SQS/GQS workflow example** demonstrating Special Quasirandom Structure identification (OUTSQS), thermal-weighted Generalized Quasirandom Structure selection (OUTGQS from gqssod), and Warren-Cowley short-range order parameters (wc_parameters.dat from gqssod). Illustrates the complete SQS/GQS pipeline: enumeration → pair-correlation-based scoring → thermal averaging across three temperatures (0K, 1000K, 1000000K). Pre-computed GULP energies (`n08/ENERGIES`) and reference outputs (OUTSQS, OUTGQS, wc_parameters.dat, thermodynamics.dat) are provided for validation; the per-configuration GULP input files (FILER=1) are regenerated on demand with `sod_comb.sh`.

- **example17**: Al/Fe substitution in a 3×3×3 supercell of cubic LaFeO₃ perovskite (space group Pm-3m, 27 Fe sites) - demonstrates the CPME-only workflow (without MC): a Constrained Periodic Motif Expansion Hamiltonian is calibrated from low-side reference data (n00–n03, 0–3 Al substitutions; 1, 1, 3, 10 inequivalent configurations) and high-side reference data (n24–n27, 24–27 Al substitutions; 10, 3, 1, 1 configurations), then used to predict ordering energies at target compositions n04 (34 configs), n05 (105 configs), and n06 (321 configs). All three CPME modes (CPME0 low-side only, CPME1 high-side only, CPMEh hybrid) are pre-computed in each target folder for comparison. FILER=-1. Set the target composition in INSOD and run with sod_cpme.sh.

- **example18**: MAPbI₃–MAPbBr₃ equimolar solid solution (x=0.5, MAPbI₁.₅Br₁.₅) in a 4×4×4 supercell of cubic perovskite (Pm-3m, 192 halide sites) — demonstrates **SQS identification via random sampling**. C(192,96)≈10⁵⁷ makes full enumeration impossible; instead 50,000 uniform random configurations are drawn with `sod_random.sh -nconf 50000 -sym on` and scored against the ideal random alloy with `sod_sqs.sh` (van de Walle criterion using species-resolved pair probabilities; legacy higher-order INSQS entries are ignored by the generalized SQS scorer). The top-ranked SQS (configuration c04258) is written as a VASP POSCAR (FILER=11, 768 atoms: 64 C + 64 N + 384 H + 64 Pb + 96 I + 96 Br). Also demonstrates the **`@MA` parent-molecule syntax**: methylammonium (MA = CH₃NH₃⁺) occupies every A-site of the parent structure (not as a substitution), declared with the `@MA` prefix in the INSOD `symbol` list. `randomsod` treats it as a spherical Pm-3m placeholder; `genersod` materialises each site into an 8-atom MA molecule with a random Shoemake orientation. Contrast with example08 (MA substitutes for Cs) and example16 (SQS on a fully enumerated ensemble).

- **example19**: Equimolar fcc CoCrFeNi alloy in a 2×2×2 conventional fcc supercell (32 metal sites: 8 Co, 8 Cr, 8 Fe, 8 Ni) — demonstrates **multinary SQS identification via random sampling** for a quaternary metallic alloy. The labelled configuration space 32!/(8!⁴)≈10¹⁷ is too large to enumerate, so 20,000 uniform random configurations are drawn with `sod_random.sh -nconf 20000 -sym on -seed 20260710`, ranked with `sod_sqs.sh` using species-resolved pair probabilities up to 6.0 Å, and the best sampled SQS (configuration c09367) is written as a CIF with `sod_gener.sh -choose bestSQS`, or equivalently `sod_gener.sh -choose 9367` (FILER=0).

- **example20**: (MA,FA)Pb(I,Br)₃ with Schottky vacancies in a 2×2×2 supercell of cubic perovskite (8 A-sites, 24 halide sites) — demonstrates **molecules and vacancies together on multi-nary target sites**. Both targets carry two substituent species plus a remaining species (`nk = 2`) and mix all three occupancy kinds `genersod` understands: the A-site is `@FA %VA @MA` (1 formamidinium, 1 vacancy, 6 methylammonium — so even the *remaining* species is a molecule), and the halide site is `Br %VX I` (1 Br, 1 vacancy, 22 I). Before 0.91 an `@` or `%` prefix on a target with `nk ≥ 2` aborted `genersod` at startup; the generic site resolver introduced in that release handles every slot of every target. Full enumeration gives 114 inequivalent configurations, each written as an 88-atom VASP POSCAR (FILER=11: 7 C + 42 H + 8 N + 8 Pb + 1 Br + 22 I), the two vacancies contributing no atoms. Contrast with example06 (vacancy on a binary target) and example08 (molecule on a binary target).

- **example21**: La₂(Zr,Sn)₂O₇ pyrochlore — the same Zr/Sn solid solution as example05, regenerated with `FILER = 0` so every `cYY/` holds a `configuration.cif`, and shipped with per-atom ¹¹⁹Sn NMR chemical shifts in `nXX/cYY/ATOMDATA`. The worked example for `sod_mace_confselect.sh` and `sod_mace_trainlocal.sh`: 531 configurations across n00–n16, 530 of them labelled (n16 is pure La₂Zr₂O₇ and has no Sn, so it exercises the no-target-element case), 4248 labelled Sn atoms. The DFT shifts come from the dataset behind example05; see `examples/example21/README` for the provenance, the conversion script, and the geometry caveat.

## Citing SOD

If you use SOD in your research work, please include a citation to this article:

*Grau-Crespo, R., Hamad, S., Catlow, C. R. A., & De Leeuw, N. H. (2007). Symmetry-adapted configurational modelling of fractional site occupancy in solids. Journal of Physics: Condensed Matter, 19(25), 256201.*
[Original Paper](http://iopscience.iop.org/article/10.1088/0953-8984/19/25/256201/meta) 


Happy SODing!!!

Ricardo Grau-Crespo (r.grau-crespo@qmul.ac.uk)
