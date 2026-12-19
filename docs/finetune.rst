.. _finetune:

Fine-tuning MACE on your own DFT
================================

A SOD study enumerates an ensemble, chooses a subset to calculate, and runs DFT
on it.  Those relaxations are already paid for, and they are exactly the
chemistry the rest of the ensemble is made of.  ``sod_mace_finetune.sh`` fits a
MACE foundation model to them, so that the potential used to rank the *whole*
ensemble knows about *this* system rather than about materials in general.

On the LiTa\ :sub:`2`\ PO\ :sub:`8` set the tool was developed against -- 90 DFT
relaxations of a 48-atom cell -- fine-tuning cut the held-out configuration
ranking error from 46.2 to 4.7 meV per cell, the force error from 0.059 to
0.012 eV/Å, and the mean per-fold rank correlation from 0.906 to 0.9996.  The
pretrained model's forces were *worse than predicting zero* (the target force
RMS is 0.039 eV/Å); the fine-tuned model is twice as good as that baseline.

Where it sits in the workflow
-----------------------------

.. code-block:: text

   sod_comb.sh              enumerate the ensemble
   sod_gener.sh             write the structures                (cheap)
   sod_mace_confselect.sh   choose which ones to calculate
   <your DFT code>          the expensive part, on the chosen few
   sod_mace_finetune.sh     fit a potential to what came back
   sod_mace_run.sh         re-rank the whole ensemble with it

The last step needs no new file format: ``sod_mace_finetune.sh train`` exports a
native MACE checkpoint, and ``sod_mace_run.sh -checkpoint`` reads it.

.. code-block:: bash

   cd SODPROJECT
   sod_mace_finetune.sh scan                    # what DFT is here
   sod_mace_finetune.sh crossval -folds 5       # how good would it be?
   sod_mace_finetune.sh train                   # the model you deploy
   sod_mace_run.sh -checkpoint finetune/mace_finetuned.model -relax

Like the other post-processing scripts it runs from ``SODPROJECT/`` (every
``nXX/``), from ``SODPROJECT/nXX/`` (that level only), or on a named level.

Commands
--------

``scan``
   What reference data is present, whether it is usable, and how much of the
   relaxation path it covers.  Reads no model, so it runs on a laptop.

``train``
   Trains on every available configuration and exports a native MACE
   checkpoint, verified against the model it came from.  This is the model you
   deploy -- and, because it has seen everything, its accuracy is not measurable
   on this data.

``crossval``
   k-fold: every configuration is scored by the model that never trained on it.
   This is where the numbers you quote come from.

``score``
   Single-point metrics for one model at the DFT geometries.  With no
   ``-weights`` it scores the pretrained model, which is the baseline any
   fine-tuning claim has to beat.

Which DFT files are needed
--------------------------

One file per configuration, found in ``nXX/cYY/``:

.. list-table::
   :header-rows: 1
   :widths: 26 20 54

   * - File
     - Per configuration
     - Notes
   * - ``vasprun.xml``
     - ~236 kB
     - Preferred: carries energy, forces and stress, and is five times smaller
       than ``OUTCAR``.
   * - ``OUTCAR``
     - ~1.1 MB
     - Fallback.  Parses to identical numbers; needed for parallel "fake NEB"
       jobs, which write one ``OUTCAR`` per image but a single ``vasprun.xml``
       for the whole calculation.
   * - ``*.extxyz``, ``*.traj``
     - varies
     - Any ASE-readable trajectory, for reference data that did not come from
       VASP.

``-source NAME`` names the file explicitly; the default probes for them in that
order.  Nothing else in a run directory is read, so **when copying back from an
HPC, take** ``vasprun.xml`` **and skip** ``WAVECAR``, ``CHGCAR``, ``CHG``,
``vaspout.h5``, ``DOSCAR``, ``EIGENVAL`` **and** ``PROCAR`` **entirely**:

.. code-block:: bash

   # on the HPC, from the SOD project root
   tar czf sod_dft.tar.gz n*/ENSEMBLE n*/c*/vasprun.xml \
                          n*/c*/configuration.cif n*/c*/CONTCAR

   # or directly
   rsync -avm --include='*/' \
     --include='vasprun.xml' --include='ENSEMBLE' \
     --include='configuration.cif' --include='CONTCAR' \
     --exclude='*' user@hpc:/path/to/SODPROJECT/ ./SODPROJECT/

``-m`` prunes the empty directories the filter leaves behind.  Preserve the
``nXX/cYY/`` structure: discovery is the same as every other pysod tool's.

Partially calculated projects
-----------------------------

A SOD enumeration normally has far more ``cYY`` directories than finished
calculations -- that is the *normal* state of a project whose configurations
were chosen by ``sod_mace_confselect.sh``.  ``scan`` uses only what is actually
there and says what it excluded:

.. code-block:: text

   90 configuration(s) with usable DFT in 1 level(s)
   45 configuration director(ies) without usable DFT (no output, or did not finish) — excluded
     n04:   90 usable of 135 enumerated, 45 without DFT (90x vasprun.xml)

Three states are told apart:

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - State
     - Default behaviour
   * - no output file at all
     - excluded, counted
   * - output present, run did not terminate normally
     - excluded (see below)
   * - output present and complete
     - used

Completeness is a cheap tail probe for ``</modeling>`` (``vasprun.xml``) or
``General timing and accounting`` (``OUTCAR``) — no marker file is needed.  It
matters because **an unfinished relaxation's last frame is not a relaxed
structure**, and using it as one corrupts the configuration-ranking metric,
which compares energies at relaxed geometries.  ``-allowincomplete`` keeps those
runs: their frames are perfectly good training data, and the code marks them so
that their endpoint never enters the ranking.

Restricting to a selection
--------------------------

``-configs FILE`` restricts the run to the configurations listed in a file, in
exactly the format ``sod_mace_confselect.sh`` writes:

.. code-block:: bash

   sod_mace_confselect.sh -n 40            # writes CONFSELECT
   # ... generate, calculate ...
   sod_mace_finetune.sh train -configs CONFSELECT

Without it, everything that carries DFT output is used — which is the natural
behaviour when you only calculated the chosen ones.  Use ``-configs`` when the
tree also holds older calculations you do not want in the training set, or to
train on part of a selection and keep the rest back.

Generating the reference data
-----------------------------

Which configurations to compute is your business, but *how* the relaxations are
started is not a neutral choice.

**Relax from the parent (ideal) configuration.**  Seeding a DFT relaxation from
a geometry that some potential has already relaxed saves ionic steps and costs
two things:

1. *The training set misses the part of the path inference actually uses.*  A
   production relaxation starts at the enumerated parent geometry.  If the DFT
   trajectories started near the minimum, their early steps are absent from the
   reference data, so the first tens of optimizer steps of every production
   relaxation run outside the training distribution.
2. *The reference set becomes partly a function of the seeding model.*  Frame 0
   of every trajectory sits at that model's minimum, where it predicts near-zero
   forces while DFT does not.  The fitted correction is then entangled with the
   model being corrected.

``scan`` measures this and warns:

.. code-block:: text

   relaxation-path coverage (median over 12 trajectories)
     initial fmax  0.249 eV/A
     final   fmax  0.045 eV/A
     first-to-last displacement  0.047 A

   NOTE: the initial forces are small (0.249 < 0.5 eV/A), so these
   relaxations most likely started from an already-relaxed geometry rather than
   from the ideal parent configuration. ...

The heuristic is an initial fmax below 0.5 eV/Å; a relaxation genuinely started
from an ideal enumerated geometry begins well above that.  Relaxing from the
parent costs more ionic steps, but every one of them is training data spanning
a range of forces the model needs.  For data you already have, the cheap repair
is a handful of DFT single points along the parent-to-relaxed path rather than
recomputing the relaxations.

Settings file
-------------

Options may also be set in ``SODPROJECT/mace_finetune_settings.yaml`` (or in
``nXX/``, which takes priority); anything on the command line wins.

.. code-block:: yaml

   data:
     source: vasprun.xml          # default: probe vasprun.xml, OUTCAR, trajectory
     configs: CONFSELECT          # restrict to a selection
     sample: displacement:0.02    # frame sampling
     allowincomplete: false

   foundation:
     model: medium-0b2
     checkpoint: null             # a local MACE model, instead of the above
     device: auto

   training:
     steps: 16000                 # optimizer steps, not epochs
     batch: 8
     mode: last-block             # readout | last-block | full
     lr: null                     # default 3e-4, or 1e-4 for mode: full
     seed: 0                      # crossval only: the fold assignment
     folds: 5                     # crossval only
     reporter: both               # rich | tb | both | none

   output:
     out: finetune
     export: mace_finetuned.model
     keepdata: false              # keep the intermediate training store
     overwrite: false             # the -force flag

Method, and why it is this way
------------------------------

Each point below cost real time to establish on the LTPO dataset; the defaults
encode the answers.

**Score single points at the DFT geometries.**  SOD DFT relaxations typically
use a loose force tolerance (``EDIFFG = -0.05``), so their endpoints are
converged only to that.  Comparing an MLIP's own minimum against such an
endpoint mixes two convergence levels and drags the MLIP's optimizer settings
into the measurement.  Evaluating the model *at* the DFT geometries compares
like with like, with no optimizer in the loop.

The two questions give genuinely different answers, and it is worth knowing
which one you asked.  On LTPO, single points at the DFT geometries put the
pretrained model's ground state at ``c049`` with Spearman 0.906, while relaxing
and ranking with the same model gives ``c079`` — the DFT ground state — and
Spearman 0.918.  The second is the better test of a *potential* and the worse
test of a *fit*, because it is dominated by how well the optimizer was
configured.  Use ``score`` to measure a model and ``sod_mace_run.sh -relax`` to
use one.

**Pool ranking per fold, not across folds.**  Each fold's model has its own
energy zero, so its predictions can only be compared with the DFT energies of
its own held-out configurations.  Concatenating five separately centred subsets
and taking one rank correlation over the union mixes five different zeros: on
LTPO that reports 0.9171 where the mean per-fold value is 0.9063 — a small,
free-looking improvement that is an artefact of the pooling.  ``crossval``
therefore reports the mean of the per-fold rank correlations.  Ranking *RMSE* is
unaffected: it is computed on differences, so it pools in quadrature to the same
46.2 meV either way.

**Split by configuration, never by frame.**  Successive ionic steps of one
relaxation are near-duplicates; a random frame split leaks and reports an error
several times better than reality.

**Small held-out sets are noise.**  On LTPO, a 9-configuration test split said
fine-tuning cut the ranking error by 23%; 5-fold over all 90 said 6.6%.  The
single split overstated the benefit fourfold.  Prefer ``crossval`` for any
number you intend to quote.

**Frames within a trajectory are near-duplicates — sample them.**  Measured on
LTPO (30 trajectories, 550 consecutive pairs): the median max atomic
displacement between consecutive ionic steps is **0.005 Å**, 96% of pairs move
less than 0.02 Å, and the median energy change is ~1 meV — *below* the accuracy
a fine-tuned model reaches.  Information is also front-loaded: the first fifth
of a trajectory spans fmax ≈ 0.25 eV/Å while the last fifth crawls around 0.07.

.. list-table::
   :header-rows: 1
   :widths: 30 25 45

   * - ``-sample``
     - frames kept (LTPO)
     - median gap
   * - ``all``
     - 100%
     - 0.005 Å
   * - ``stride:3``
     - 38%
     - 0.012 Å
   * - ``displacement:0.02`` (default)
     - 27%
     - 0.022 Å
   * - ``displacement:0.05``
     - 14%
     - 0.048 Å
   * - ``fmax:6``
     - 32%
     - 0.013 Å

``displacement:D`` keeps a frame once the structure has moved more than D from
the last kept one — dense early, sparse late, adapting to each trajectory.
``fmax:N`` stratifies over the force range instead.  ``stride:N`` is cheapest
but blind: it thins informative early frames at the same rate as redundant late
ones.  All of them always keep the first frame and the last.

This was tested rather than assumed, at **matched optimizer steps** — at 32% of
the frames an epoch is a third as long, so equal epochs would have confounded
dataset size with training budget:

.. list-table::
   :header-rows: 1
   :widths: 24 16 12 16 16 16

   * - ``-sample``
     - train frames
     - steps
     - E RMSE
     - F RMSE
     - stress RMSE
   * - ``all``
     - 1681
     - 4220
     - 6.2 meV/cell
     - 0.0191 eV/Å
     - 0.0266 GPa
   * - ``displacement:0.02``
     - 540
     - 4216
     - **5.6**
     - **0.0168**
     - **0.0224**
   * - ``fmax:6``
     - 458
     - 4234
     - 5.8
     - 0.0201
     - 0.0287

Subsampling did not cost accuracy — it improved it, on all three metrics, using
68% fewer frames at the same compute, with identical rank correlation (0.9979)
and the same ground state.  The rebalancing argument beats the data-volume one:
the frames removed were redundant near-equilibrium ones skewing the loss.  Two
caveats: this is one dataset, and the advantage is modest (~10%), so read it as
"subsampling is safe and much cheaper" rather than as a large effect.

**Specify the budget in optimizer steps, not epochs.**  Frame sampling changes
steps-per-epoch by a factor of three, so an epoch count is not portable.
``-steps`` derives the epoch count from the training-set size.

**Scan the budget; do not inherit one.**  On LTPO, held-out error fell
monotonically over a 16-fold range with no optimum inside it:

.. list-table::
   :header-rows: 1
   :widths: 12 12 16 18 12 18 12

   * - steps
     - epochs
     - train E
     - held-out E
     - gap
     - held-out F
     - gap
   * - 992
     - 16
     - 13.4
     - 15.7 meV/cell
     - 1.17×
     - 0.0282 eV/Å
     - 1.03×
   * - 1984
     - 32
     - 9.2
     - 12.5
     - 1.36×
     - 0.0229
     - 1.08×
   * - 4216
     - 68
     - 5.6
     - 9.3
     - 1.66×
     - 0.0183
     - 1.17×
   * - 7998
     - 129
     - 3.6
     - 6.5
     - 1.82×
     - 0.0155
     - 1.30×
   * - 15996
     - 258
     - 2.3
     - 4.1
     - 1.80×
     - 0.0131
     - 1.49×

Two things to take from this.  First, **more steps kept helping** — an initial
guess of ~5000 steps would have produced a model roughly twice as bad in energy
as the data supports.  Second, overfitting is asymmetric: forces have ~10³ more
labels than energies and their gap grows slowly, while the energy gap widens
faster but then *stops* while held-out error keeps falling.  A widening gap
alongside falling held-out error is not a stopping criterion on its own.

Because no optimum was found, the budget is a cost judgement.  Scan two or three
points on your own data — a 2-fold ``crossval`` at each is enough to see the
trend — before committing to the full run.

**Solve for the loss weights.**  Raw energy, force and stress terms differ by
three to four orders of magnitude, so hand-picked weights are wrong by orders of
magnitude.  The tool measures them on a deterministic probe pass and solves for
the intended contribution ratio.  Forces are weighted at least as heavily as
energy: on relaxation-trajectory data a pretrained MLIP is often worse at forces
than predicting zero, and force accuracy is what makes relaxed geometries — and
hence energies — correct.

**Energy alignment is composition-aware.**  An MLIP's absolute energy zero
differs from DFT's.  Within one ``nXX`` the composition is fixed and the
mismatch is a single constant; across levels it is one constant *per element*,
so per-element shifts are fitted by least squares — which reduces exactly to the
single-constant case when composition is fixed.  Ranking is reported *per
level*, because ranking across compositions is not meaningful without formation
energies.

**Layer freezing rather than multi-head replay.**  MACE's own recommended route
attaches a second readout head and replays ~10k structures from the pretraining
distribution to prevent catastrophic forgetting.  This tool freezes the lower
layers instead, deliberately:

- *Retention buys little here.*  The SOD workflow enumerates orderings, relaxes
  them and ranks them — inference sits inside the fine-tuning domain.  Replay
  gradients oppose the fine-tuning objective, so you would trade in-domain
  accuracy for a property the workflow never exercises.
- *The binding constraint is data volume, not forgetting.*  A SOD study supplies
  tens to a few hundred independent configurations against ~9M parameters.
  Freezing most of the network is a regulariser matched to that; replay adds
  foundation-distribution samples, not more configurations of your chemistry.
- *Forgetting was measured, not assumed.*  On LTPO, drift from the pretrained
  model was 5–8 meV/atom and 1–6% in relative forces on untrained elements and
  binaries.  **Molecules were the exception, at 30–50%.**

Use ``mace_run_train --multiheads_finetuning`` directly if the fine-tuned model
will be reused outside the chemistry it was fitted to, or on molecular or
low-coordination systems.

**Verify the export.**  A pickled MACE module that silently disagrees with the
model it came from is worse than no export, so the round-trip is checked against
the wrapper and a model that drifts is refused rather than written.

What this does not do
---------------------

- **No uncertainty estimate.**  No ensembles, no committee disagreement.
- **Near-equilibrium only.**  Relaxation trajectories contain little
  off-equilibrium information, so a model fitted this way is not validated for
  molecular dynamics or for strongly distorted geometries.  Add rattled or
  high-temperature frames if you need that.
- **No second, model-aware selection round.**  Re-selecting the next DFT batch
  using the fine-tuned model's own descriptors or errors — active learning — is
  a natural extension and is not implemented.
- **Degeneracies play no part.**  They matter for thermodynamic averaging over
  the ensemble, not for fitting: each configuration is a distinct structure and
  enters the loss once.  ``ENSEMBLE`` is read only to report how much of a level
  has been calculated.

Installation
------------

``scan`` needs numpy, torch, ASE and mace-torch.  Training and scoring also need
``nvalchemi-toolkit``, exactly like ``sod_mace_run.sh``.  See
`pysod/README.md <https://github.com/rgraucrespo/sod/blob/master/pysod/README.md>`_
for the pinned stack, and set ``SOD_PYTHON`` to the interpreter that has it.
