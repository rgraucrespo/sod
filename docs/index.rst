SOD Documentation
=================

**SOD** (Site Occupancy Disorder) is a toolkit for modelling site-occupancy
disorder in periodic solids using the supercell ensemble method. It enumerates
symmetry-inequivalent atomic configurations, generates calculator-specific
input files, and provides statistical-mechanical analysis tools.

**Source code on GitHub:** `github.com/rgraucrespo/sod
<https://github.com/rgraucrespo/sod>`_ — releases, examples, and issue tracker.

Key Features
------------

- **Project setup from a CIF**, with the substitution count worked out for your supercell
- **Symmetry-aware enumeration** of inequivalent configurations in supercells
- **Multi-nary and multi-target** substitutions on multiple sites
- **Flexible input generation** for GULP, LAMMPS, VASP, CASTEP, and Quantum ESPRESSO
- **Statistical analysis** in canonical and grand-canonical ensembles
- **Constrained Periodic Motif Expansion (CPME)** effective Hamiltonian fitted from ab initio training data
- **Cluster expansion (CE)** fitting for binary site disorder
- **Monte Carlo sampling** of configuration space at finite temperature with either CPME or CE (:doc:`cpme_mc`)
- **Special Quasirandom Structures (SQS)** and generalized GQS methods
- **Machine-learning potentials** via MACE, with GPU-batched energies and relaxation
- **Configuration selection** for expensive calculations, from frozen MACE descriptors
- **Per-atom property learning** from sparse DFT labels on those same descriptors
- **MACE fine-tuning** on a study's own DFT relaxations, to rank its own ensemble
- **Average structure as a CIF**, with the finite-temperature site occupancies a diffraction refinement would report
- **Comprehensive examples** covering diverse disorder models

Quick Start
-----------

From the top of the unpacked SOD source tree, build SOD and run the example
in a temporary project. It uses the bundled energies and requires only the
compiled SOD tools. See :doc:`installation` for build requirements.

.. code-block:: bash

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

SOD writes 71 inequivalent configurations representing 35,960 arrangements.
The comparison checks that the configuration indices match the bundled energy
table before you copy it. The calculation writes ``probabilities.dat`` and
``thermodynamics.dat`` in ``n04/``. The final line prints the results directory.

Use ``--help`` with the core SOD commands to see where to run them and which
files they read and write.

- To start with your own structure, see :doc:`cif2sod`.
- To compute new energies, see :doc:`calculators`.
- For a system too large to enumerate, see :doc:`random`.

How this documentation is organised
-----------------------------------

**Getting started** introduces the method and gets SOD built on your machine.
**Running SOD** follows the standard workflow in order: enumerate the
configurations, generate and run the calculations, then analyse the ensemble.
**Alternatives to enumeration** covers what to do when enumerating the
configurations and averaging over all of them is out of reach: sampling,
quasirandom structures, and effective Hamiltonians. **Reference** holds the
worked examples, terminology and citations.

.. toctree::
   :maxdepth: 2
   :caption: Getting started

   overview
   installation

.. toctree::
   :maxdepth: 2
   :caption: Running SOD

   cif2sod
   enumeration
   calculators
   mace
   confselect
   finetune
   trainlocal
   vasp_nmr
   thermodynamics
   sod2cif

.. toctree::
   :maxdepth: 2
   :caption: Alternatives to enumeration

   random
   sqs_gqs
   cpme_mc

.. toctree::
   :maxdepth: 2
   :caption: Reference

   examples
   glossary
   citing

.. toctree::
   :maxdepth: 1
   :caption: Project links

   GitHub repository <https://github.com/rgraucrespo/sod>
