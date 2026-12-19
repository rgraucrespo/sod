.. _constrained-periodic-motif-expansion-cpme-and-monte-carlo-mc:

Monte Carlo (MC)
================

Choosing a Hamiltonian
----------------------

SOD runs finite-temperature Metropolis Monte Carlo with either CPME or CE.
In ``INMC``, put the Hamiltonian line immediately after the seven standard
data values (after the random seed). The examples below show the full input
for each option.

.. list-table::
   :header-rows: 1

   * - Hamiltonian
     - Line in ``INMC``
     - Model inputs
   * - :ref:`mc-cpme`
     - ``hamiltonian CPME``
     - Energies at the low substitution levels. High-side reference energies
       and target-level calibration are optional.
   * - :ref:`mc-ce`
     - ``hamiltonian CE``
     - A fitted ``ce.model`` for one binary substitution target. Use
       ``sod_cefit.sh`` to fit it from configuration energies.

An ``INMC`` with just the seven standard data values selects CPME for
compatibility with existing projects. Use the explicit Hamiltonian line
when adding options below it.

For either Hamiltonian, put the requested temperatures in ``TEMPERATURES``,
one per line in kelvin, and run ``sod_mc.sh`` from :term:`SODPROJECT`. Run
``sod_mcstat.sh`` from the target composition directory for thermodynamic
integration. If that directory contains outputs from both Hamiltonians,
select them with ``-hamiltonian CPME`` or ``-hamiltonian CE``. The fixed-temperature
CE coupling ladder uses ``-hamiltonian CE_LAMBDA``.

For uniform random sampling without a Hamiltonian, use ``sod_random.sh``
(see :ref:`random-sampling`).

.. _mc-cpme:

Constrained Periodic Motif Expansion (CPME)
-------------------------------------------

CPME builds an effective Hamiltonian for a disordered crystal by decomposing
its energy into contributions from periodic motifs.  The fitted Hamiltonian can
then be evaluated for every configuration at a target composition, or used by
the MC sampler when full enumeration is impractical.

Concept
~~~~~~~

The energy of a configuration is written as a sum of site interaction energies
up to four-body motifs:

.. code-block:: none

   E = V0 + sum_i V1(i) + sum_{i<j} V2(i,j)
       + sum_{i<j<k} V3(i,j,k) + ...

The interaction terms are fitted from :term:`reference energies` at low
substitution levels (``n00`` to ``n04``) and, when available, from symmetric
high-substitution levels (``nM`` to ``n(M-4)``), where ``M`` is the number of
substitutable sites.

Three Hamiltonian variants are used:

- ``CPME0``: low-side expansion only.
- ``CPME1``: high-side, or hole, expansion only.
- ``CPMEh``: weighted hybrid of ``CPME0`` and ``CPME1``.

The per-order ``epsilon`` scale factors and the hybrid ``alpha`` / ``eta``
parameters are controlled by ``SODPROJECT/cpme.model`` for the target level
specified in ``INSOD``.  Optional calibration energies are read from
``nXX/ENERGIES``.

CPMEh Hybrid Weighting
~~~~~~~~~~~~~~~~~~~~~~

``CPMEh`` blends the low-side energy estimate :math:`E^{(0)}(x)` and the
high-side estimate :math:`E^{(N)}(x)` using a piecewise power-law scheme
parameterised by two values in ``cpme.model``:

- **alpha** (default 2.0): sharpness of the composition-space transition.
  ``alpha > 1`` guarantees continuous first derivatives at the blend boundaries.
  ``alpha = 2`` gives a smooth sigmoidal curve.
- **eta** (default 0.0): log-scale asymmetry.  ``eta > 0`` keeps the low-end
  CPME dominant for a larger composition range; ``eta < 0`` does the same for
  the high-end CPME.

Let :math:`x = n/N` be the composition (substitutions / total sites) and
:math:`x_\mathrm{ref} = p/N` where :math:`p` is the CPMEorder truncation.

For :math:`x \le x_\mathrm{ref}` the low-end CPME is within its explicitly
fitted motif range and receives full weight:
:math:`w_0 = 1,\; w_N = 0`.
Similarly, for :math:`x \ge 1 - x_\mathrm{ref}`:
:math:`w_0 = 0,\; w_N = 1`.

In the central region the rescaled coordinate
:math:`u = (x - x_\mathrm{ref}) / (1 - 2x_\mathrm{ref})`
runs from 0 to 1, and the weights are:

.. math::

   w_0 = \frac{e^\eta (1-u)^\alpha}{e^\eta (1-u)^\alpha + u^\alpha},
   \qquad
   w_N = 1 - w_0.

The crossover point where :math:`w_0 = w_N = 0.5` shifts with ``eta``:

.. math::

   u_\mathrm{cross} = \frac{e^{\eta/\alpha}}{1 + e^{\eta/\alpha}}.

With ``eta = 0`` the weighting is symmetric around the mid-composition.

CPME Workflow
~~~~~~~~~~~~~

CPME building proceeds in two phases.

**Phase 1 — Referencing** fits the motif interaction terms V from DFT at boundary
concentrations and produces initial energy predictions for the target level:

1. Run ``sod_comb.sh`` to create ``EQMATRIX`` and the required ``nXX/ENSEMBLE`` files.

2. Run DFT for the low-side reference levels (``n00``–``n04``) and, for CPMEh, the
   symmetric high-side levels.  Place energies in ``nXX/ENERGIES`` using the
   two-column format ``m  E_nm`` (configuration index and energy in eV).

3. Run ``sod_cpme.sh`` from :term:`SODPROJECT` (no ``cpme.model`` needed).

``sod_cpme.sh`` reads the target substitution level from ``INSOD`` and writes
CPME outputs under the target folder:

- ``nXX/CPME0/ENERGIES`` — low-side predictions.
- ``nXX/CPME1/ENERGIES`` — high-side predictions, when high-side training data
  are available.
- ``nXX/CPMEh/ENERGIES`` — hybrid predictions, when both sides are available.
- ``cpme.model.tmp`` in :term:`SODPROJECT` — suggested control file with a
  bisection-selected ``calib_config_list``; rename to ``cpme.model`` to use on
  future runs.
- ``nXX/cpme.model`` — copy of the ``cpme.model`` file used for the run, when
  present (kept as a record).

Each predicted ``ENERGIES`` is an ordinary indexed two-column file, so the level
can be analysed like any other: copy the level's ``ENSEMBLE`` next to the chosen
``CPMEx/ENERGIES`` and run ``sod_stat.sh`` there (:doc:`thermodynamics`).

**Phase 2 — Calibrating** (optional) fits the epsilon correction terms ε from a
small set of DFT calculations at the target concentration, improving accuracy:

1. Run ``sod_gener.sh -choose <indices>`` for the indices listed in
   ``calib_config_list`` from ``cpme.model.tmp``.  Compute their DFT energies and
   add them to ``nXX/ENERGIES``.

2. Rename ``cpme.model.tmp`` → ``cpme.model``, then re-run ``sod_cpme.sh``.

After Phase 2, ``cpme.model.tmp`` is rewritten with the fitted epsilon values
(``n_calib=0``) and can be renamed to ``cpme.model`` for subsequent runs without
re-fitting.

cpme.model Format
~~~~~~~~~~~~~~~~~

SOD stops if it cannot parse the model controls or encounters non-finite
scale factors or hybrid parameters. CPME1 requires high-side reference data
for the fully substituted cell and at least the one-hole level.

``SODPROJECT/cpme.model`` selects the Hamiltonian variant and calibration policy for
the target level specified by ``INSOD``.  Blank lines and comment lines starting
with ``#`` are ignored.  When present, SOD copies this file to ``nXX/cpme.model`` as
a record of the control data used for that target.

.. code-block:: none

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

The calibrated Hamiltonian is:

.. code-block:: none

   E(c) = V0 + ε₀ + ε₁·T₁(c) + ε₂·T₂(c) + ... + εK·TK(c)

``ε₀`` is an additive energy offset in eV (default 0.0); ``ε₁``–``εK`` are
multiplicative scale factors for the per-order motif contributions (default 1.0).

``n_calib`` controls calibration:

- ``0``: no calibration; ``epsilon``, ``alpha``, and ``eta`` are read directly
  from ``cpme.model``.
- ``1`` to ``9``: fit ``epsilon`` from the first ``n_calib`` entries in
  ``calib_config_list`` using energies from ``nXX/ENERGIES``.  ``alpha`` and
  ``eta`` are always taken from ``cpme.model`` (they are not fitted).  When
  ``n_calib`` < CPMEorder+1, the higher-order epsilons are taken from
  ``cpme.model`` and only the lower-order ones are fitted.

After a successful calibration run (Phase 2), ``cpme.model.tmp`` is rewritten with the
fitted epsilon values and ``n_calib=0``.  Rename it to ``cpme.model`` to lock in those
parameters for subsequent runs without re-fitting.

**Calibration scoring.**  The score reported after fitting is leave-one-out
cross-validation (LOO-CV) RMSE when there are enough configurations for each
fold to remain a determined system (``n_calib - 1 > CPMEorder``).  Otherwise
it falls back to in-sample RMSE.  The output label reads ``-> LOO-CV X eV``
or ``-> X eV`` accordingly.  LOO-CV is a more honest estimate of
generalisation error than the in-sample RMSE, which is always optimistic when
the number of calibration configurations is small relative to the number of
fitted parameters.

CPME Monte Carlo workflow
~~~~~~~~~~~~~~~~~~~~~~~~~

Set ``hamiltonian CPME`` after the seven standard ``INMC`` data values.
CPME counts production samples and equilibration trials and runs a
separate Metropolis chain for each temperature in ``TEMPERATURES``.

Example ``INMC``:

.. code-block:: none

   # Symmetry reduction (0 = off, 1 = on)
   1
   # Production steps
   24000
   # Starting configuration ('random' or space-separated site indices)
   random
   # Write trace (0 = off, 1 = write MCTRACE)
   0
   # Equilibration steps
   2400
   # Restart probability
   0.01
   # Random seed (-1 = system clock, >0 = fixed integer)
   12345
   hamiltonian CPME

From :term:`SODPROJECT`, run:

.. code-block:: bash

   sod_mc.sh

Metropolis sampling drives the walk with the CPME Hamiltonian, so it always
requires the reference energies (``n00``/``n01``/``n02``/…).

.. note::

   **Incremental swap energies.**  Each Metropolis step swaps one occupied
   site for one hole, so ``mcsod`` updates the CPME energy *incrementally*:
   only the cluster terms that contain the removed or added site change, which
   reduces the per-step cost from :math:`O(L^k)`/:math:`O(H^k)` to
   :math:`O(L^{k-1})`/:math:`O(H^{k-1})` (expansion order :math:`k`,
   :math:`L` substitutions, :math:`H = N_\text{pos} - L` holes).  The full
   recompute is still used for the starting configuration, the
   equilibration→production transition, the occasional restart move, and a
   periodic resync that bounds floating-point drift; results are numerically
   equivalent to a full recompute at every step.  The speedup grows with the
   larger of :math:`L` or :math:`H` and with the expansion order, so it is
   largest for dilute (or near-full) substitutions in large cells.  The swap
   also draws its added site directly from a maintained list of holes
   (:math:`O(1)`) rather than by rejection sampling, keeping the move proposal
   cheap and robust at any cell size and filling fraction.

MC Output
~~~~~~~~~

The Metropolis walk is driven by the Hamiltonian, so its output lives under the
``CPMEx`` variant directory together with the energies:

- ``nXX/MCT_TTTK/CPMEx/ENSEMBLE``, ``ENERGIES``, ``OUTMC``, and optionally
  ``MCTRACE`` for Metropolis at integer-labelled temperature ``TTT`` K.
- ``INMC`` is copied next to the sampling output (``nXX/MCT_TTTK/CPMEx/INMC``).

``ENSEMBLE`` and ``ENERGIES`` share the same configuration index ``m``.  ``OUTMC`` describes the
sampler, symmetry handling, ENSEMBLE row semantics, acceptance statistics, sample
energy statistics, epsilon values, and block-average SEM estimates.

Metropolis ``ENSEMBLE`` rows are already sampled with the CPME energy bias, so
their weights are visit counts.

MC Thermodynamics
~~~~~~~~~~~~~~~~~

After running Metropolis at multiple temperatures, run ``sod_mcstat.sh`` from
the target-level directory, for example:

.. code-block:: bash

   cd n12
   sod_mcstat.sh -hamiltonian CPME

List one positive temperature in kelvin per line in ``../TEMPERATURES``.
Blank lines and ``#`` comments are allowed. Temperatures must have distinct
integer parts because these determine the ``MCT_*K`` directory names.
Sampling runs from cold to hot with a fresh starting configuration at each
temperature and a single random stream for the ladder. The first production
sample is the state after equilibration, so acceptance counts exclude it.

For integration, provide at least two temperatures. ``sod_mcstat.sh`` uses
the variant in ``../cpme.model`` or the sole available variant when that
file is absent. Keep ``OUTMC``, ``ENSEMBLE`` and ``ENERGIES`` together.
The program checks the temperatures, visit counts, file fingerprints
and fitted Hamiltonian across the ladder. Rerun ``sod_mc.sh`` for older
outputs that lack these records.

``thermodynamics.dat`` reports U, F and S per supercell. The infinite-temperature
energy averages each motif over all occupations at fixed composition.
Integration uses local quadratics in inverse temperature.
``thermodynamics_cpme.dat`` gives the trapezoid F, quadratic minus trapezoid F,
and estimated standard errors for U, F and S. Check the difference by refining
the temperature grid. The errors propagate eight-block energy estimates
assuming independent chains and exclude integration and equilibration errors.
Runs shorter than 32 samples give ``NA`` for unavailable errors.

Example
~~~~~~~

``examples/example15/`` demonstrates the CPME/MC workflow for Si/Ge substitution
in alpha-quartz:

.. code-block:: bash

   cd examples/example15
   sod_cpme.sh
   sod_mc.sh

The committed regression references compare ``n12/CPMEh/ENERGIES`` (cpmesod
enumeration energies) and ``n12/MCT_300K/CPMEh/OUTMC`` (Metropolis MC output).

.. _mc-ce:

Cluster Expansion (CE)
----------------------

Fitting a binary cluster expansion
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~


From SODPROJECT or a composition directory, run ``sod_cefit.sh scan`` to
match sparse ``ENERGIES`` rows to occupations in ``ENSEMBLE``.
Pass ``-configs CONFSELECT`` to restrict the scan to an existing selection.
The scan reports labelled counts and any requested configurations without
energies. It supports one binary substitution target and reads total energies
in eV. Standard Python is sufficient for the scan.


For the basis report, provide an ``INCE`` file in the project or composition
directory, or pass its path with ``-ince``. The first data line is the maximum
cluster order (2–6). Enter one cutoff in Å per line for each order starting at
two. Lines beginning with ``#`` are comments. The compiled batch wrapper
``sod_cefeatures.sh`` supplies integer orbit sums to
``pysod.cefit.evaluate_features``.

Once the basis and labels are ready, install NumPy with the optional ``[ce]``
extra and run:

.. code-block:: bash

   sod_cefit.sh crossval -folds 5
   sod_cefit.sh train

Both commands accept ``-configs CONFSELECT``. Cross-validation reports a
held-out prediction for each configuration. The final fit uses all selected
observations and writes ``ce.model`` at the project or composition level after
verifying its energies with the compiled reader. Find the reports and keyed
predictions under ``cefit/crossval/`` and ``cefit/train/``. Identical calls reuse
complete results. Use ``-force`` to replace an earlier fit.

Use ``-offsets per-level`` when only within-composition energy differences
are meaningful. These models export the interaction energy, with zero constant
and point coefficients. Use ``-weights uncertainty`` to fit against positive
total-energy uncertainties supplied as ``configuration_id sigma_eV`` rows in
each level's ``ERRORS`` file.

Fit options and diagnostics
^^^^^^^^^^^^^^^^^^^^^^^^^^^

Without ``-configs``, fitting uses every configuration with a matching energy
in the requested scope. From SODPROJECT it pools the levels. From ``nXX/`` it
uses that composition alone. A configuration explicitly selected in
``CONFSELECT`` must have an energy for ``crossval`` or ``train`` to proceed.
The default is ``-offsets absolute -weights uniform``, which assumes all
energies share a reference and weights each per-parent-cell residual equally.

Cross-validation defaults to five folds and seed zero. Use ``-folds K`` and
``-seed N`` to change them. Folds spread the energies within each composition
across the held-out sets. If a fit or a training fold cannot resolve all the
requested interactions, the command identifies the unresolved combinations
and stops. Consider adding configurations or reducing the basis. For numerical
diagnostics, ``-rcond VALUE`` sets the relative singular-value threshold
(``0 < VALUE < 1``). If omitted it is set from floating-point precision and
the matrix dimensions.

The optional ``cefit_settings.yaml`` sets CLI defaults. A composition-level
copy takes priority when run in that level. Command-line options override the
file, and a ``configs`` path in YAML is relative to the settings file.
Reading this file requires PyYAML. You can omit the file and pass options
on the command line.

.. code-block:: yaml

   data:
     configs: CONFSELECT
   fit:
     offsets: absolute
     weights: uniform
   validation:
     folds: 5
     seed: 0


Each run writes ``OUTCEFIT``, ``predictions.tsv``, and ``manifest.json``. Fit
errors are in meV per parent cell. The manifest records the input signature
and coefficients, and the cross-validation table identifies the held-out
fold for every prediction.


.. _running-monte-carlo-with-the-fitted-model:

CE Monte Carlo workflow
~~~~~~~~~~~~~~~~~~~~~~~

Run ``sod_mc.sh`` from SODPROJECT. It uses ``ce.model`` from the target level
when present and otherwise uses the project copy. Use ``-model FILE`` to
select a different model. The target substitution count comes from INSOD.

Use the seven standard ``INMC`` data values, followed by ``hamiltonian CE`` and an
optional ``mc_cell na nb nc`` line. CE requires zero for symmetry reduction
and restart probability. Its production and equilibration lengths are in
sweeps. For example:

.. code-block:: text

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


With just two active sites each trial has a 50% chance of staying put
to avoid alternating between states in lockstep.
One sweep attempts one swap per active site, except at pure compositions
where no swaps are possible. Explicit starting indices use the usual global
SOD atom numbering for the MC cell. With ``mc_cell`` omitted the run uses the
INSOD repeats. With a different cell the run rounds to the nearest integer
substitution count at the requested composition and reports the actual x.
The cell must be large enough to represent every fitted cluster.

The temperatures in ``TEMPERATURES`` are run from hottest to coldest, with each
temperature starting from the previous final configuration. CE runs with
compiled SOD and the fitted model. It needs no Python, EQMATRIX or CPME
reference energies. Results go in ``nXX/MCT_TTTK/CE/OUTMC``. With fixed
ECIs, the summary contains mean energy, its block standard error, heat capacity, acceptance,
the exact finite-cell random energy and the maximum drift in the incremental
energy. Energies are total eV unless labelled per active site or per parent
cell. Heat capacity is in eV/K. With tracing enabled, ``MCTRACE`` records the
phase, sweep, total energy and accepted swaps. Each temperature directory
has an integer-K label. The sampler rejects temperatures that would share
a directory. ``sod_mcstat.sh`` can integrate the
CE temperature ladder as described below.

Temperature-dependent interactions
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

To use temperature-dependent ECIs, place a file with the suffix ``.dT``
beside the model selected by ``sod_mc.sh``. For example, the sidecar for
``n02/ce.model`` is ``n02/ce.model.dT``, and the sidecar for
``-model models/oxide.model`` is ``models/oxide.model.dT``. Use one
``orbit_id slope`` row per fitted orbit whose ECI depends on temperature.
Copy the orbit IDs from the model. Blank lines and ``#`` comments are allowed.
Duplicate or unknown IDs and nonfinite slopes are rejected.

The coefficient at temperature T is J(T) = J(0) + T × slope, with T in K
and the slope in eV per cluster instance per K. Omitted slopes are zero.
The constant and point terms stay fixed. The sampler keeps the previous
configuration and recomputes its energy and the exact random reference
with the effective ECIs at the new temperature.

``OUTMC`` records the sidecar path and fingerprint, the slope convention
and the effective ECIs. With any nonzero slope, the energy means, random
reference, variance and block error have the ``effective_`` prefix.
``effective_fluctuation_eV_per_K`` is the energy variance divided by kBT².
Physical entropy and heat capacity require accounting for the temperature
derivatives of the Hamiltonian. ``sod_mcstat.sh`` accepts fixed ECIs,
including an all-zero slope file.

Try it with example15
^^^^^^^^^^^^^^^^^^^^^

In a scratch copy of ``examples/example15``, put ``2`` on the first line of
``INCE`` and ``3.3`` on the second. This selects pair clusters up to 3.3 Å.
Run ``sod_cefit.sh crossval -folds 5`` and ``sod_cefit.sh train`` using the
included reference energies. Then use the CE ``INMC`` above, set
``TEMPERATURES`` to 300 and 900 K on separate lines, and run ``sod_mc.sh``.
This exercises the commands end to end with a small pair basis.

CE production snapshots
~~~~~~~~~~~~~~~~~~~~~~~

To save CE production configurations, add ``snapshots N``, where N is a
positive interval in sweeps. With a shorter production run, it saves the
final production state. Under each temperature's ``CE/`` directory,
``SNAPSHOTS`` uses the Metropolis ENSEMBLE format. Each sampled visit has
weight one, including repeated states. ``mc_supercell.cif`` describes the
MC cell in the same global atom order, including spectator sites.
Molecule placeholders remain single sites, as in SOD's ``supercell.cif``.
Use the snapshot cell geometry for analysis when ``mc_cell`` differs from
INSOD. Set ``snapshots`` to the same interval as ``n_meas`` to replay a
:ref:`local probe histogram <mc-local-probes>` from the same configurations.

Integrating CE Monte Carlo free energies
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For a temperature ladder with fixed CE interactions, run
``sod_mcstat.sh -hamiltonian CE`` from the target level directory after sampling at
two or more temperatures. The temperatures come from the project-level
``TEMPERATURES`` file. Each requested CE output must have the same model
fingerprint, repeat cell, composition and exact random reference. Older CE
summaries without the fingerprint require a new sampling run.

The compiled calculation integrates the mean energy minus the exact
finite-cell random energy as a function of β = 1/(kBT). The integrand at
β = 0 is exactly zero. The output file ``thermodynamics_ce.dat`` reports
results per parent cell:

.. list-table::
   :header-rows: 1

   * - Columns
     - Meaning
   * - T_K
     - Sampling temperature in K
   * - U_eV, E_rand_eV
     - Sampled mean and exact random energy
   * - dE_eV, dF_eV, dS_eV_per_K
     - SRO energy, free energy and entropy relative to the random ensemble at the same finite-cell composition
   * - sem_dE_eV, sem_dF_eV, sem_dS_eV_per_K
     - Block standard errors propagated through the integration weights
   * - dF_trap_eV, dF_quadrature_eV
     - Trapezoid free energy and the local-quadratic result minus the trapezoid result

The error propagation assumes independent temperature estimates. Correlations
between temperatures in a warm-start ladder are unavailable. Missing block
errors are reported as ``NA`` where they affect a result. The first-interval
``β·|ΔE|`` in the header uses the total MC-cell energy. Together with the
quadrature difference it can flag an under-resolved ladder. Use a grid
approximately uniform in β, and compare with a finer grid when the
quadrature difference matters.

Coupling integration at a fixed temperature
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

To obtain the CE short-range-order free energy at one temperature, put
that temperature in ``TEMPERATURES`` and add ``lambda_ladder 16`` to the CE
``INMC``. Replace 16 with the number of intervals K. Run ``sod_mc.sh`` from
SODPROJECT and then run ``sod_mcstat.sh`` from the target ``nXX/`` folder. If
temperature-ladder outputs are also present, select the coupling run with
``sod_mcstat.sh -hamiltonian CE_LAMBDA``.

Use ``SOD_MC_JOBS=4 sod_mc.sh`` to sample up to four λ points concurrently.
In this mode every point starts from the configuration specified in ``INMC``
and runs its own equilibration. For a random start, each point draws its
own starting configuration. Check equilibration at the strongest
coupling when choosing the sweep count. A fixed positive seed defines a
reproducible stream for each point, independent of worker count among
parallel runs. The default one-worker mode uses warm starts. The complete
ladder summary is published after all points finish successfully.

Let V(T) be the sum of order-two and higher interactions using the ECIs at
the target temperature, including any ``.dT`` slopes. The constant and point
terms cancel at fixed composition. The sampler applies λ to V(T), with
λ = k/K for k = 1 to K. In serial, each point starts from the preceding
configuration. The sampler measures the unscaled V(T), which is the derivative with
respect to λ. At λ = 0 the mean is the exact finite-cell random value
V_rand(T), so that point needs no sampling. The integral of ⟨V(T)⟩_λ −
V_rand(T) from λ = 0 to 1 gives the SRO free energy relative to the random
ensemble at the same composition.

The completed ladder is in ``nXX/MCT_TTTK/CE_lambda/OUTMC``. Its ``point`` rows
give the index, λ, mean derivative and block standard error in total
supercell eV. The recorded ``point_directory`` contains the per-point
``LAMBDA_k/`` folders, including any traces or snapshots requested in
``INMC``. A coupling trace reports the unscaled derivative.

``thermodynamics_ce_lambda.dat`` reports V at λ = 1, the exact random
reference, their difference, and the SRO free energy in eV per parent cell.
It includes propagated block standard errors assuming independent point
estimates, and the composite Simpson result minus the trapezoid result
as a quadrature check. With one interval it uses the trapezoid alone. Missing
errors and an unavailable quadrature comparison are shown as ``NA``.

Canonical CE heat-capacity peaks by cell size
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For an initial estimate of where the finite-cell heat capacity peaks, add
``critical_scan`` to ``INMC`` after ``hamiltonian CE``. Use a random start and a
model with fixed ECIs. List at least two repeat triples in a project-level
``CE_CELLS`` file, one space-separated ``na nb nc`` per line. For example:

.. code-block:: text

   4 4 4
   6 6 6
   8 8 8

Each cell must represent every fitted cluster and the exact mixed
composition in INSOD. ``CE_CELLS`` supplies the repeats for this mode, so omit
``mc_cell`` and ``lambda_ladder`` from ``INMC``. Put at least three temperatures
in ``TEMPERATURES`` to sample both sides of the expected maximum, then run
``sod_mc.sh`` from SODPROJECT. Each cell starts its own ladder at the hottest
temperature. Its outputs are in ``nXX/MCT_TTTK/CE_cells/NAxNBxNC/``.

To run cell sizes concurrently, use ``SOD_MC_JOBS=4 sod_mc.sh`` from
SODPROJECT. The number sets the maximum concurrent cells and defaults to
one. Each cell still runs its temperature ladder in sequence and starts
each colder point from the preceding configuration. With a fixed seed,
the serial and parallel scans produce the same files. With seed ``-1``,
parallel workers seed their generators from operating-system entropy.

Run ``sod_mcstat.sh -critical`` from the composition directory. It checks
that all requested outputs use the same model and composition and writes
``critical_ce.dat``, one row per cell. Each row reports the sampled maximum
heat capacity in eV/K per parent cell. For a unique interior maximum it also
reports the adjacent sampled temperatures and the vertex of the local
three-point quadratic. An ``edge`` maximum or a ``tied`` maximum has no
interpolated temperature. The adjacent temperatures describe grid
resolution. Use compatible shapes, a finer temperature grid near the peak,
and repeated sampling when assessing how the peak shifts with cell size.
Each reported temperature is a finite-cell estimate.

Observables for CPME and CE
---------------------------

Warren–Cowley parameters from Monte Carlo
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

CE runs measure the fitted pair and higher-order cluster correlations during
production. To measure extra pair orbits, append a line such as
``observe_cutoffs 8.0`` to INMC after ``hamiltonian CE``. The cutoff is in Å,
and the CE repeat cell must be wide enough for those orbits as well as the
fitted ones. For CPME, append ``hamiltonian CPME`` and ``observe_cutoffs CUTOFF``
to enable pair measurements in its finite supercell. In either mode,
``n_meas 10`` is the default interval and an optional ``n_meas N`` line changes
it. The interval is in sweeps. For CPME, each sweep is one trial per active
site, while its production length is still specified in trial steps.

``OUTMC`` reports the number of observations, stride (sweeps for CE and
steps for CPME), and number and length of complete blocks. The
``correlation`` records list orbit ID, order, multiplicity, diameter in Å,
mean, block standard error, exact finite-cell random correlation and
a flag for membership of the CE model. CE multiplicities are per parent
cell. CPME multiplicities count instances in the finite supercell, and
the CE model flag is zero. The ``warren_cowley`` records list pair-orbit ID,
α and its block standard error. Positive α denotes like-ion clustering.
For a random mixed finite cell with N sites, standard α tends to
−1/(N−1). At pure compositions α is undefined. Unavailable values are
reported as ``NA``.

For a saved CPME run, go to a concrete sample directory such as
``n12/MCT_300K/CPMEh/`` and run ``sod_mcobs.sh 300 3.3``, giving the sampling
temperature in K and the desired pair cutoff in Å. It writes ``OUTOBS`` from
the ``ENSEMBLE`` visit counts and the project geometry. Visit counts already
reflect the Boltzmann sampling. The visit histogram lacks time ordering, so
the replay reports means with no block error estimate.

.. _local-probe-environments-and-ce-snapshots:
.. _mc-local-probes:

Local probe environments
~~~~~~~~~~~~~~~~~~~~~~~~

To count the substituted neighbours around a non-active parent species,
add ``environment SYMBOL CUTOFF`` to INMC after the Hamiltonian line.
For example, ``environment Pb 3.5`` measures the number of Br neighbours
around each Pb in the halide perovskite. The cutoff is in Å. Use separate
lines to request multiple probes or cutoffs. This works for CE and CPME
and uses their usual ``n_meas`` production interval. All sites of a probe
species must have the same number of active neighbours for the requested
cutoff. The cutoff must be shorter than half the simulation cell's
smallest perpendicular width.

For each environment request, ``OUTMC`` lists the coordination number and
probe count, followed by ``env_hist`` rows for zero through that many
substitutions. Each row gives the observed fraction, its block standard
error, and the exact finite-cell random fraction. The fractions sum to
one. The error estimate uses blocks of configurations, with the probes
averaged within each configuration.
