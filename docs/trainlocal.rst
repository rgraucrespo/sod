.. _trainlocal:

Per-atom properties from sparse DFT labels
==========================================

``sod_mace_run.sh`` gives every configuration an energy.  ``sod_mace_trainlocal.sh``
answers a different question: given expensive DFT values for a *site-resolved*
property — an NMR shielding or chemical shift, a core-level binding energy —
calculated for only a fraction of the configurations, predict that property for
every atom in the whole ensemble.

The method is a frozen foundation model with a small learned readout.  A
pretrained MACE checkpoint provides, for each atom, the rotation-invariant part
of its node features from every message-passing layer.  Those weights are never
touched.  On top of them one small scalar readout is fitted per target element,
using only the atoms someone has actually calculated:

.. code-block:: text

   h_i     = frozen MACE invariant descriptors (full periodic structure)[i]
   x_i     = element-specific feature scaler(h_i)
   y_pred  = inverse target scaler_Z( readout_Z(x_i) )

The property is read out **per atom**.  Nothing is summed over the cell, and no
atomic energy contribution is reinterpreted as the requested property.

Installation
------------

The Python stack is optional and is not installed by ``make``.  Unlike
``sod_mace_run.sh`` this tool does **not** need NVIDIA ALCHEMI: it uses MACE's own
calculator to extract descriptors, so ``numpy``, ``torch``, ``ase`` and
``mace-torch`` are enough, and a CPU is sufficient — a GPU only makes it faster.
Point ``SOD_PYTHON`` at the interpreter that has them:

.. code-block:: bash

   export SOD_PYTHON=~/miniconda3/envs/nvalchemi/bin/python

See `pysod/README.md <https://github.com/rgraucrespo/sod/blob/master/pysod/README.md>`_
for the pinned versions.

Labels: the ATOMDATA file
-------------------------

Put the values you have in an ``ATOMDATA`` file beside the structure in
``nXX/cYY/``.  Each line gives an atom and its value:

.. code-block:: text

   # atom_index property_value
   19  -646.027564
   20  -648.436890
   22  -647.095304

The index is the atom's **1-based position in that structure's atom ordering** —
not an index within the target species, and not read off a CIF label suffix.
Row order is free, blank lines and ``#`` comments are ignored, and Fortran ``D``
exponents are accepted.

Only some atoms and only some configurations need a file.  A configuration with
no ``ATOMDATA`` is simply unlabelled and still receives predictions.  A value of
exactly zero is a label like any other, and a file that is empty or contains only
comments is reported as having no labels rather than read as zeros.  Anything
malformed — a non-integer index, an index outside ``1..N_atoms``, a duplicate, a
NaN — is an error naming the file and the line, never a silently discarded row.

Unlabelled atoms still matter.  When learning Sn shifts in a La–Zr–Sn–O solid,
every La, Zr, O and unlabelled Sn stays in the periodic graph: they shape the
environment of the atoms that do carry labels.

Usage
-----

.. code-block:: bash

   sod_mace_trainlocal.sh train   [-settings FILE] -out DIR [options]
   sod_mace_trainlocal.sh predict -trained DIR     -out DIR [options]

Like the other post-processing scripts it runs from ``SODPROJECT/`` (every
``nXX/`` level), from ``SODPROJECT/nXX/`` (that level only), or on a named level.
A root-level training run **pools** labels across levels into one readout per
element; it does not fit an independent readout in each folder.

``predict`` applies a saved bundle in any compatible project.  It reads no
``ATOMDATA`` at all and modifies neither the model nor its transforms, so it can
be pointed at a fresh ensemble that has never been calculated.

Re-running, and resuming
------------------------

A workflow with DFT in the middle is not run once from top to bottom; it is run,
abandoned for a week, and resumed.  So running the same command twice is a
*resume*, not a repeat: a finished run is reported as already done and nothing
is recomputed, without so much as loading the foundation model.

What makes that safe is that "already done" has to mean *this* run rather than
merely *a* run.  Every run records the arguments its results depend on in a
``run_signature`` block in ``training_manifest.json``, and a later call compares
its own against it:

* **the same arguments** — the existing run is returned, untouched;
* **different arguments** — refused, naming each argument that differs, because
  a different ``-alpha``, ``-elements``, label file or grouping is a different
  result and reusing one for the other would be silently wrong;
* **``-force``** — the run directory is replaced, whichever of those it is.

Two things are deliberately *not* part of the signature, since including them
would force an expensive redo for no change in what was asked: ``-device``,
because cuda and cpu differ in the last bits of a float rather than in meaning,
and the digest of a resolved foundation model, because checking it would mean
downloading a model in order to decide not to use it.  Both are recorded in the
bundle's metadata, where the run's actual provenance belongs.

A run whose per-configuration ``ATOMDATA_PRED`` files have since been deleted is
**not** treated as complete, even when its signature matches: reporting a
finished result while the files it names are missing is the same class of silent
gap that the coverage checks elsewhere exist to prevent.  A run interrupted
before its model was saved is a partial run, and falls back to the ordinary
refusal to write into a directory that is not empty.

From Python
-----------

``sod_mace_trainlocal.sh`` is a command-line skin
(``pysod/cli/mace_trainlocal.py``) over two importable workflows.  A notebook
calls them directly rather than shelling out, which is worth doing for more than
tidiness: Jupyter discards the exit status of a ``!command``, so a failed run
looks like a successful one and the next cell reads a stale file.

.. code-block:: python

   from pysod.mace import trainlocal

   run = trainlocal.train("/path/to/SODPROJECT", elements=["Sn"],
                          out="runs/sn_shift", property_name="shift_119Sn",
                          units="ppm")
   run.model_id                                  # what the bundle is called
   run.metrics["Sn"]["held_out"]["mae"]           # honest error, held-out
   run.predictions.n_atoms                        # how many sites were predicted

   pred = trainlocal.predict(run.model_dir, "/other/SODPROJECT",
                             out="runs/sn_pred")

``levels`` is the optional second argument: omit it for every ``nXX/`` in the
project, or pass a list to restrict the run.  Keyword names are the option names
spelled out (``property_name``, ``structure_format``, ``group_by``,
``outer_folds``, ``write_predictions``), and ``say=`` takes the progress
reporter — pass ``say=lambda *_: None`` for silence.  Both functions return
objects (``TrainingRun``, ``Predictions``) whose ``reused`` flag says
whether the work was done now or found already done.

The settings file is a command-line feature, not a workflow one: a call from
Python passes its arguments as arguments.  Nothing is read from
``mace_trainlocal_settings.yaml`` behind a notebook's back.

Settings file
-------------

Options may also be set in ``SODPROJECT/mace_trainlocal_settings.yaml``; anything on
the command line wins.  Unlike ``mace_run_settings.yaml`` a per-level copy is *not*
consulted — a pooled multi-level run has to resolve one property, one unit
convention and one foundation model, so a stray ``nXX/mace_trainlocal_settings.yaml``
is an error rather than a silent choice between incompatible settings.

.. code-block:: yaml

   property:
     name: NMR_chemical_shift_119Sn
     units: ppm
     reference: "DFT 119Sn isotropic chemical shift, referenced as in the source data"

   data:
     structure: relaxed.cif   # default: from the INSOD FILER value
     format: cif              # only needed when the filename does not say
     labels: ATOMDATA
     elements: [Sn]           # omit to infer from the labels

   foundation:
     model: medium-0b2        # or an explicit checkpoint below
     checkpoint: null
     device: auto             # auto | cuda | cpu

   readout:
     type: ridge              # the only readout

   ridge:
     alpha_grid: [1.0e-6, 1.0e-4, 1.0e-2, 1.0, 100.0, 10000.0]
     fixed_alpha: 1.0

   validation:
     group_by: configuration  # or composition
     outer_folds: 5
     inner_folds: 3
     seed: 42

   output:
     predict_all: true
     atom_predictions: ATOMDATA_PRED
     overwrite: false

Why the readout is linear, and the only one
-------------------------------------------

A ridge regression is the whole of the trained model.  That is a deliberate
choice rather than a starting point, and it rests on three things.

**The descriptors were built for it.**  MACE's own energy head is essentially
linear in the same invariant node features: the architecture is designed so that
a linear map over them yields a physical per-atom scalar.  An isotropic chemical
shift is another per-atom scalar.  The nonlinearity has already happened, inside
the message passing.

**The datasets are small on purpose.**  The point of the tool is to need as few
DFT calculations as possible -- 5 to 10 % of a configurational space, which is a
few hundred labelled atoms.  That is not a regime where extra capacity pays.

**It was measured, not assumed.**  A ``D -> 64 -> SiLU -> 1`` network was
compared with ridge on identical splits of a real dataset.  Given enough epochs
it does fit the *training* data better than ridge, so the capacity is real --
but every bit of that extra fit made held-out accuracy worse, and under honest
grouped early stopping it stopped before ever reaching ridge's training error.
The structure a linear readout was missing turned out to be noise rather than
signal.  The network also cost fifty to a hundred times more to fit.

Inference speed, by contrast, is *not* an argument either way: the readout is
about 1 microsecond per atom against 5.5 milliseconds for extracting the
descriptors, so which readout you use is a rounding error on any prediction.

None of this proves a linear readout is right for every property.  A target with
genuine nonlinearity -- core-level binding energies, where charge state and
screening matter and geometry alone underdetermines the answer -- could well
need more, and the module is structured so that another readout can be added
beside ``RidgeReadout`` without disturbing the preprocessing, the assessment or
the bundle.

Validation: the unit is a configuration, never an atom
------------------------------------------------------

This is the single most important thing to understand about the numbers this
tool reports.

A DFT calculation of a site-resolved property returns a value for **every**
target atom in that configuration at once.  So the moment a configuration is
used for training, all of its target atoms carry labels.  Those atoms share a
calculation, a geometry and a composition; they are not independent samples of
anything.  Splitting them across a train/test boundary would put atoms of one
calculation on both sides and report an error nobody could reproduce on a
configuration they had not already calculated.

The unit of independent validation is therefore a configuration, and there is
deliberately no option to split by atom.  ``group_by: composition`` goes further
and holds out whole ``nXX`` levels, which measures transfer across composition
rather than only to unseen configurations at a familiar composition.

The assessment protocol depends on how many labelled *groups* there are — not
how many labelled atoms, which is the number that flatters a small dataset:

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Labelled groups
     - Assessment
   * - 4 or more
     - Nested grouped cross-validation.  Up to 5 outer folds assess; up to 3
       inner folds inside the outer *training* data select the ridge alpha.
   * - 2 or 3
     - Leave one group out, with alpha fixed.  Tuning is disabled and the run
       says so.
   * - 1
     - Nothing can be held out.  The training fit is reported and generalisation
       metrics are marked unavailable.

Inside every outer split the held-out labels touch nothing: not the feature
scaler, not the target scaler, not alpha selection.  After
assessment, final settings are chosen within all the development labels and
everything is refitted on them — and those fitted predictions are kept separate
from the held-out ones, because a residual from the all-label fit is a fitted
residual, not a result.

Output
------

A run directory holds the model and the reports:

.. list-table::
   :header-rows: 1
   :widths: 32 68

   * - File
     - Contents
   * - ``model/``
     - ``bundle.json`` (property, checkpoint digest, descriptor width, element
       table, structure and atom-index convention, versions, seeds, splits) and
       ``readouts.npz`` (each element's transforms and readout as plain arrays)
   * - ``resolved_settings.yaml``
     - the effective settings, after defaults, file and command line
   * - ``training_manifest.json``
     - every input path with its content digest, and the label counts
   * - ``validation_splits.json``
     - the actual per-element group assignments and seeds
   * - ``metrics.json``
     - per-element assessment and baseline metrics, clearly labelled
   * - ``validation_predictions.csv``
     - held-out predictions with truth, residual, fold and assessment kind
   * - ``predictions.csv``
     - the final model's prediction for every eligible atom

and one file per configuration:

.. code-block:: text

   # property: NMR_chemical_shift_119Sn
   # units: ppm
   # model_id: trainlocal-9723477623189a0c
   # structure: relaxed.cif (cif)
   # elements: Sn
   # atom_index predicted_value
   19  -646.031204
   20  -648.402117

Every atom of a trained element appears, labelled or not, sorted by atom index.
No other element does.  A configuration containing no atom of a trained element
still gets a file — an explicit empty result, so that a missing prediction and a
genuinely empty one cannot be confused.

Input files are never touched.  Predictions are never written into ``ATOMDATA``,
and the tool refuses to start if the prediction filename would collide with the
label or structure filename.  Existing results are refused by default and
replaced only with ``-force``; the check runs over every target level *before*
any descriptor work, so a run cannot abort half done.

From predicted values to a spectrum
-----------------------------------

A prediction is per atom; a spectrum is per configuration.  ``PEAKS`` is the
bridge SOD already had — one line per configuration, one number per peak, read
positionally by ``peaks2spec`` — and ``sod_atomdata2peaks.sh`` converts one into
the other, so nothing downstream changes:

.. code-block:: bash

   sod_mace_trainlocal.sh train -out runs/sn_shift   # writes cYY/ATOMDATA_PRED
   sod_atomdata2peaks.sh                             # writes nXX/PEAKS
   sod_p2s.sh                                        # in each nXX/: SPECTRA, XSPEC
   sod_stat.sh                                       # ensemble average

``ATOMDATA`` and ``PEAKS`` are two renderings of the same numbers rather than
competing formats, and each is shaped by its job.  ``ATOMDATA`` names the atom
every value belongs to and may be sparse in both atoms and configurations, which
is what training on the fraction somebody could afford to calculate requires.
``PEAKS`` is anonymous and rectangular — a level is a fixed composition, so every
configuration in it has the same number of target atoms — which is what
broadening a whole level requires.  Converting is therefore just: sort each
configuration's values by atom index, drop the index, one row per configuration
in ``cYY`` order.  Pass ``-file ATOMDATA`` to convert measured labels instead of
predictions, or ``-file ATOMDATA,ATOMDATA_PRED`` to take the measured value in
each configuration where it exists and a prediction elsewhere. The tool reports
how many configurations used each source. Mixed inputs must still have the same
number of values in every configuration.

What makes this worth a tool rather than a shell one-liner is that ``PEAKS`` rows
are positional in the same way ``CELL`` rows are: row *m* is broadened and then
weighted by configuration *m*'s degeneracy, so one absent configuration does not
leave a gap — it shifts every later row onto the wrong degeneracy, and the
resulting average spectrum looks entirely plausible.  Coverage is checked against
the level's ``ENSEMBLE`` before anything is written, and an incomplete or ragged
level is an error rather than a file.  A composition with no atom of the target
element has no spectrum and is skipped explicitly, with a message.

Values are written at full double precision, because the right number of decimals
for ppm and for eV are not the same.  Degeneracies and Boltzmann weights stay in
``statsod``, where they belong; this step reads the ``ENSEMBLE`` header for its
configuration count and nothing else.  It needs no machine-learning stack: it is
text in, text out, and runs under any Python 3.

.. code-block:: text

   $ sod_atomdata2peaks.sh
   Converting ATOMDATA_PRED to PEAKS in 17 level(s) under /home/me/pyro
     wrote n00/PEAKS: 1 configurations x 16 peaks, values from -642.05 to -642.05
     ...
     n16: no values in any ATOMDATA_PRED -- no target atom at this composition,
     so no spectrum. Nothing written.

Each level then needs an ``INP2S`` beside its ``PEAKS`` giving the grid and the
broadening — see :doc:`thermodynamics` — before ``sod_p2s.sh`` will run.

Running the conversion twice is harmless.  The expensive tools compare a
recorded signature to decide whether their work is already done; this one costs
a file read, so the result itself is the comparison: a ``PEAKS`` identical to
what the run would write is left alone and reported as up to date, and one that
*differs* is a real collision and is refused without ``-force``.  Nothing is
overwritten silently either way, and the check is exact rather than inferred.

The conversion is importable as well, for a notebook running the chain from
``ATOMDATA`` to a spectrum:

.. code-block:: python

   from pysod import atomdata2peaks

   done = atomdata2peaks.convert("/path/to/SODPROJECT")
   done.span                       # the value range over every level
   [entry.level.name for entry in done.written]

Reproducibility
---------------

The saved bundle records the exact foundation checkpoint's path, size and SHA-256
digest, and re-verifies that digest every time the model is loaded.  A pathname is
not an identity: a checkpoint file can be replaced, and a floating name such as
``medium`` resolves through a cache to whatever is there today.  Predictions from
different bytes would be meaningless, because the readout was fitted in *that*
checkpoint's feature coordinates, so a mismatch is an error naming both digests.
``-embedcheckpoint`` copies the checkpoint into the bundle for an offline-usable
copy.

The model identifier is derived from the fitted numbers themselves, so an
identical refit is visibly identical and any change to a coefficient changes the
id stamped into every prediction file.  Descriptor extraction is made
deterministic on CUDA for this reason; CPU and CUDA still differ from each other
in the last bits, so the device is recorded too.

The bundle is a scalar-property predictor.  It is not, and must not be used as,
a newly trained interatomic potential.

Example
-------

``examples/example21`` is the La₂(Zr,Sn)₂O₇ pyrochlore solid solution with
per-atom ¹¹⁹Sn NMR chemical shifts from DFT: 531 configurations spanning
n00–n16, 4248 labelled Sn atoms, and one configuration (n16) that contains no Sn
at all, so that the empty-result path is exercised by real data rather than a
fixture.

.. code-block:: bash

   cd examples/example21

   # choose what to calculate -- no DFT needed for this step
   sod_mace_confselect.sh -fraction 0.10 -elements Sn -cache descriptors.npz

   # learn from the labels that are there, and predict everywhere else
   sod_mace_trainlocal.sh train -out runs/sn_shift

   # apply the saved model with no labels present at all
   sod_mace_trainlocal.sh predict -trained runs/sn_shift/model -out runs/pred

The example's ``README`` describes where the labels come from, how the atom
indices were verified against the source dataset, and the one caveat that
matters for interpreting anything fitted there: the shifts were calculated on
DFT-relaxed geometries while the structures shipped are the ideal ones SOD
generates, so a model fitted on it maps an idealised geometry onto a
relaxed-geometry target.

What the results do and do not mean
-----------------------------------

.. warning::

   Producing a value for every target atom does not establish that those values
   are reliable everywhere.  Read this section before quoting a number.

- Training on DFT labels learns **that** DFT target under **that** reference
  convention, and nothing more general.
- Isotropic shielding and referenced chemical shift are different quantities and
  must not be mixed in one run.  Neither must binding energies for different core
  levels, or energies referenced differently.
- A site-centred observable can depend on physics beyond the finite receptive
  field of a local model.  Adding a readout does not extend MACE's
  message-passing range.
- Long-range electrostatics and screening can matter for core-level binding
  energies; geometry alone may be insufficient when different electronic states
  share similar structures.  See `Phys. Rev. B 109, L121109
  <https://link.aps.org/doi/10.1103/PhysRevB.109.L121109>`_.
- Many symmetry-related or nearly repeated atoms are not many independent
  configurations.
- Results from grouped cross-validation are a **development** assessment.  If you
  compare readout families, or change the design after looking at them, an
  untouched external set would be needed for a final independent number.
- Version 1 reports no uncertainties.  There is deliberately no column called
  ``uncertainty``, because no uncertainty method is implemented.

Train on the geometry the DFT values belong to.  If the labels describe a
relaxed DFT structure, select that structure — unless you intend to learn a
mapping from an ideal input to a relaxed-geometry target, which is a legitimate
choice and is exactly what example21 does.  The bundle records which structure
file was used, so the two cannot be confused later.
