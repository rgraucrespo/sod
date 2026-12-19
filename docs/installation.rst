Installation
============

Requirements
------------

SOD is distributed as a source archive and is built from two layers. The
enumeration, sampling and statistical-mechanics programs are compiled from
Fortran source with GNU Make; the ``pysod`` Python layer adds project setup from
a CIF, calculator output readers and the MACE machine-learning tools. The Python
layer is optional, installed separately, and nothing in the compiled side
depends on it — so the requirements below are all that a complete, working SOD
installation needs.

The minimum requirements are:

- **GNU-compatible ``make``** (available on all Unix-like systems)
- **Fortran 2003 compiler** (``gfortran``, ``ifort``, ``flang``, or equivalent)
  — tested with ``gfortran`` 9.x and later

Older Fortran compilers may not support the allocatable array and derived-type
features used in the compiled programs.

Optional, for the Python layer only:

- **Python 3.9 or later**. ``sod_cif2sod.sh``, ``sod_vasp_nmr.sh`` and
  ``sod_atomdata2peaks.sh`` need nothing beyond the standard library; the MACE
  tools need the stack pinned in :doc:`mace` and ``pysod/README.md``.

Obtaining the source
--------------------

Download the SOD release archive, for example ``sod0.93.tar.gz``, and copy it
to a directory that will contain the installation. Let this parent directory be
called ``ROOTSOD``.

Unpack the archive with:

.. code-block:: bash

   tar xzvf sod(version).tar.gz

This creates a versioned SOD directory inside ``ROOTSOD``, for example
``ROOTSOD/sod0.93/``.

Source tree
-----------

In the released package:

- ``sod/src/`` contains the Fortran source of the compiled programs
- ``sod/bin/`` contains the compiled binaries and the shell wrappers
- ``sod/sgo/`` contains the space-group operator library
- ``sod/pysod/`` contains the optional Python tools (see :doc:`mace`)
- ``sod/examples/`` contains the worked examples
- ``sod/docs/`` contains the sources of this documentation

Building SOD
------------

Change into the unpacked SOD directory and compile all executables with:

.. code-block:: bash

   cd ROOTSOD/sod(version)
   make all

This builds the executables in the ``bin`` directory with ``-O2``. Use
``make DEBUG=1`` for runtime checks and debug symbols.

To install executables and scripts system-wide (default prefix ``/usr/local``):

.. code-block:: bash

   make install              # installs to /usr/local/bin
   make install PREFIX=/opt  # installs to /opt/bin

``make install`` installs the compiled programs and wrappers. The Python
wrappers in a source tree can find the bundled ``pysod`` package. CIF import
and other standard-library workflows need only Python 3. The MACE tools also
need the optional dependencies described below.

To remove build products, run:

.. code-block:: bash

   cd ROOTSOD/sod(version)
   make clean

Making the executables available
--------------------------------

Add the ``bin`` directory to your shell ``PATH`` so that the SOD executables
and wrapper scripts can be called from any working directory.

For example:

.. code-block:: bash

   export PATH=$PATH:ROOTSOD/sod(version)/bin

To make this persistent, add that line to your ``.bashrc`` or equivalent shell
startup file.

Configuring external calculators
---------------------------------

``sod_comb.sh`` and ``sod_gener.sh`` write a ``job_sender`` script that invokes
the external calculator in each configuration directory.  By default
``job_sender`` calls the bare executable name (``vasp``, ``gulp``, ``lmp``,
``castep``, or ``pw.x``).  To use a different name or wrapper, export the
relevant variable in your ``~/.bashrc``:

.. code-block:: bash

   export SOD_VASP=vasp_std      # VASP
   export SOD_GULP=gulp6         # GULP
   export SOD_LAMMPS=lmp_mpi     # LAMMPS
   export SOD_CASTEP=castep19    # CASTEP
   export SOD_QE=pw.x            # Quantum ESPRESSO

The variable is inherited by ``job_sender`` from your interactive shell; no
sourcing or alias tricks are needed.  The default bare command is used when the
variable is unset.

Optional: machine-learning potentials (pysod)
---------------------------------------------

The Python tools in ``pysod/`` (see :doc:`mace`) are **optional**.  They are not
built by ``make``, nothing else in SOD depends on them, and the regression suite
skips their test when they are absent.  Install them only if you want MACE
machine-learning-potential energies or relaxation.

They need PyTorch, ASE, MACE and the NVIDIA ALCHEMI toolkit.  A dedicated conda
environment keeps that stack isolated from the system Python:

.. code-block:: bash

   conda create -n nvalchemi python=3.12
   conda activate nvalchemi

   # 1. PyTorch matching your CUDA runtime. cu130 shown; pick the build for your
   #    driver from https://pytorch.org, or omit --index-url for a CPU-only build.
   pip install torch --index-url https://download.pytorch.org/whl/cu130

   # 2. NVIDIA ALCHEMI toolkit (pulls in nvalchemi-toolkit-ops), ASE and MACE
   pip install nvalchemi-toolkit ase mace-torch

   # 3. Optional cuEquivariance acceleration. Match the ops wheel to your CUDA
   #    major version: cu13 for CUDA 13, cu12 for CUDA 12.
   pip install cuequivariance-torch cuequivariance-ops-torch-cu13

All of these are on PyPI.  ALCHEMI requires Python 3.11-3.13.  A GPU is
optional — ``sod_mace_run.sh -device cpu`` works without CUDA, just slowly.

Installing ``pysod`` itself
~~~~~~~~~~~~~~~~~~~~~~~~~~~

Running the tools out of a source tree needs nothing: the wrappers put the
package on ``PYTHONPATH`` themselves.  Installing it is for everything else —
importing ``pysod`` from a notebook or a script of your own, from any directory:

.. code-block:: bash

   $SOD_PYTHON -m pip install ".[mace]"      # from the SOD directory
   make install-python                        # the same command, as a target

``$SOD_PYTHON -m pip``, never a bare ``pip``: installing into a different
interpreter from the one the wrappers use is the likeliest way to end up with a
package that is installed and never found.  The extras follow the dependency
tiers — no extra at all for the stdlib-only tools, ``[mace]`` for descriptors,
selection and fine-tuning, ``[alchemi]`` for the batched evaluation and
relaxation that ``sod_mace_run.sh`` uses.

Order matters, and pip cannot enforce it: ``pip install pysod`` on its own gives
a library that reads and writes SOD's files but cannot enumerate or sample
anything, because the compiled programs are built by ``make``.  ``pysod.run``
looks for them on ``PATH`` or at ``SOD_BIN`` and says what to build when they
are missing.

Verify the environment with:

.. code-block:: bash

   python -c "import torch, ase, mace, nvalchemi; print(torch.cuda.is_available())"

The tools are driven through ``bin/sod_mace_run.sh`` like every other SOD program.
The environment does **not** need activating; instead tell the wrapper which
interpreter to use, once, in your ``~/.bashrc``:

.. code-block:: bash

   export SOD_PYTHON=~/miniconda3/envs/nvalchemi/bin/python

To include the ``sod_mace`` case when running the regression suite, point
``SOD_PYTHON`` at that interpreter:

.. code-block:: bash

   SOD_PYTHON=~/miniconda3/envs/nvalchemi/bin/python ./bin/sod_run_tests.sh

The versions this stack was developed and validated against are listed in
``pysod/README.md``, which is the only place they are recorded.  ``sod_mace``
also depends on a few private APIs of ``nvalchemi-toolkit`` 0.2.0; they are
listed in ``PRIVATE_APIS`` in ``pysod/mace/backend.py`` and checked before every
run, so an incompatible toolkit fails at startup naming the missing attribute
rather than part-way through a relaxation.  ``bin/sod_run_tests.sh`` runs the
same check, so an upgrade that breaks it shows up in ``make test``.

Main programs and scripts
-------------------------

The build provides the main compiled executables together with shell wrappers in
``bin/``. Typical entry points (always use the ``sod_*.sh`` wrappers, not the
bare executables directly):

- ``sod_comb.sh`` — configuration enumeration and input-file generation
- ``sod_stat.sh`` — canonical statistical analysis
- ``sod_gcstat.sh`` — grand-canonical statistical analysis
- ``sod_cpme.sh`` — CPME Hamiltonian fitting and evaluation
- ``sod_mc.sh`` — Monte Carlo sampling with CPME or CE (see :doc:`cpme_mc`)
- ``sod_mcstat.sh`` — thermodynamic integration of CPME or CE Monte Carlo outputs (run from ``nXX/``)
- ``sod_sqs.sh`` / ``sod_gqs.sh`` — SQS/GQS quasirandom structure identification
- ``sod_gener.sh`` — regenerate calculator input files after changing ``FILER`` or a template
- ``sod_mace_run.sh`` — MACE machine-learning-potential energies and relaxation (optional; see :doc:`mace`)
- ``sod_random.sh`` — uniform random sampling of configuration space (see :doc:`random`)

A local copy of this documentation can be built with ``make docs`` (which runs
``make -C docs html`` and needs the packages in ``docs/requirements.txt``); the
result lands in ``docs/_build/html``.

Verifying the installation
--------------------------

After compilation, you can verify that the executables are visible with a
command such as:

.. code-block:: bash

   which sod_comb.sh

If the path is set correctly, this should point to the SOD ``bin`` directory.

Running the regression tests
-----------------------------

Verify the build is correct by running the regression test suite from the
top-level SOD directory:

.. code-block:: bash

   make test
   # or equivalently:
   ./bin/sod_run_tests.sh

This runs the combsod, genersod, statsod, cpmesod, randomsod, mcsod, mcstatsod,
gcstatsod, sqssod, gqssod and sod_mace workflows against committed reference
outputs.  All tests should pass; tests whose optional inputs or dependencies are
missing report ``SKIP`` and do not fail the suite.

Troubleshooting
---------------

**Compilation fails: "gfortran: command not found"**
   Install the GNU Fortran compiler. On macOS with Homebrew: ``brew install gcc``.
   On Linux (Debian/Ubuntu): ``apt-get install gfortran``.

**Compilation fails with "Error: Unrecognized option"**
   Your compiler is too old. SOD requires Fortran 2003 or later. Update your
   compiler or use a different one (e.g., ``ifort``).

**Scripts not found after adding ``bin/`` to ``PATH``**
   Verify your ``.bashrc`` or shell startup file was edited correctly, and run
   ``source ~/.bashrc`` (or equivalent) to reload your shell environment.
   Then test with ``which sod_comb.sh``.

**Regression tests fail**
   Most often due to floating-point tolerance issues on different platforms.
   Check the test output for specific failures. Contact the SOD developers
   if failures persist.

Next steps
----------

For an introduction to the code and workflow, see :doc:`overview`.
For worked examples, see :doc:`examples`.
