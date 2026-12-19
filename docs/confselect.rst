.. _confselect:

Choosing which configurations to calculate
==========================================

An enumerated ensemble is almost always larger than the number of expensive
calculations anyone can afford.  ``example21`` has 531 configurations; a DFT NMR
calculation on each is not a reasonable ask.  The question is which subset to
spend the budget on.

``sod_mace_confselect.sh`` answers it using the frozen descriptors of a
pretrained MACE model.  Those cost no DFT, so the whole selection can be made
**before** committing to a single calculation.

It is deliberately ignorant of what you are going to calculate.  Choosing
configurations for DFT NMR shifts, for core-level binding energies, or for
energies and forces to fine-tune a potential with, is the same problem: cover
the atomic environments the ensemble contains, with as few calculations as
possible.  Nothing in the tool refers to a property.

Where it sits in the workflow
-----------------------------

.. code-block:: text

   sod_comb.sh              enumerate the ensemble
   sod_gener.sh             write the structures        (cheap)
   sod_mace_confselect.sh   choose which ones to calculate
   <your calculator>        the expensive part, on the chosen few
   sod_mace_trainlocal.sh   learn from them, predict the rest

The structures have to exist before the selection can look at them, which is why
``sod_gener.sh`` comes first — generating structures is cheap; calculating them
is not.  For an ensemble so large that even writing every structure is
impractical, a mode that builds each configuration in memory from ``ENSEMBLE``
and ``supercell.cif`` would be the natural extension; it is not implemented.

Usage
-----

.. code-block:: bash

   sod_mace_confselect.sh -fraction 0.10 -elements Sn -include endmembers
   sod_mace_confselect.sh -n 200
   sod_mace_confselect.sh n04 -n 20 -cache descriptors.npz

Like the other post-processing scripts it runs from ``SODPROJECT/`` (every
``nXX/``), from ``SODPROJECT/nXX/`` (that level only), or on a named level.
Exactly one of ``-n`` or ``-fraction`` is required: "choose some configurations"
does not mean anything.

Settings file
-------------

Options may also be set in ``SODPROJECT/mace_confselect_settings.yaml``;
anything on the command line wins.  The budget may live in either place, but
exactly one of ``n`` or ``fraction`` has to be set somewhere — "choose some
configurations" does not mean anything.

.. code-block:: yaml

   data:
     structure: configuration.cif   # default: from the INSOD FILER value
     elements: Sn                   # whose environments to cover; 'all' for every atom

   foundation:
     model: medium-0b2
     device: auto

   selection:
     strategy: coverage             # coverage | stratified | random | degeneracy
     fraction: 0.10                 # or: n: 53
     include: endmembers            # always calculate the pure end compositions
     seed: 42

   output:
     selection: CONFSELECT
     cache: descriptors.npz         # so a rerun at another budget is instant

Most of these are properties of the project rather than of one invocation —
which structure file to read, which foundation model describes it, whose
environments matter — so putting them in the file and varying only the budget
on the command line is the usual way to work:

.. code-block:: bash

   sod_mace_confselect.sh -fraction 0.05
   sod_mace_confselect.sh -fraction 0.20 -force

Options
-------

``-n N`` / ``-fraction F``
   The budget, as a count or a share of the candidates.

``-elements LIST``
   Whose environments must be covered, separated by commas or spaces --
   ``-elements Li,O`` and ``-elements Li O`` are the same thing.  ``all`` (the
   default) counts every atom, which is what you want when the calculations will
   produce energies and forces.  Name an element and only that element's
   environments are covered, which is what you want for a site-resolved property
   such as an NMR shift.  This is the single most important option, because it
   decides what "coverage" means.

   Anything that is not a chemical symbol or ``all`` is refused by name.  Since
   the option takes several values, a level typed *after* it would otherwise be
   swallowed as one of them; the error says so.

``-strategy NAME``
   ``coverage`` (default), ``stratified``, ``random`` or ``degeneracy``.
   See below.

``-include LIST`` / ``-include-file FILE``
   Configurations that must be selected whatever the strategy would have
   chosen.  Each entry is a configuration (``n04/c07``), a whole level
   (``n04``), or the word ``endmembers``.  See *Configurations you already know
   you want*, below — this is usually the most consequential thing you will
   set after the budget.

``-structure NAME`` / ``-format cif|vasp``
   Which structure file to read.  By default it follows the INSOD ``FILER``
   value, as ``sod_mace_run.sh`` does.

``-model NAME`` / ``-checkpoint PATH`` / ``-device auto|cuda|cpu``
   The foundation model used to describe the environments.

``-cache FILE``
   Store the descriptors.  Extracting them is the only slow part, so a cached
   rerun at a different budget or strategy is instant.  The cache records which
   structure file and element filter it was built with, and is ignored if either
   differs.

``-seed N``, ``-out FILE``, ``-force``, ``-q``
   Seed for the strategies that draw at random; where to write the selection;
   overwrite an existing one; be quiet.

The strategies
--------------

**coverage** — greedy facility location over atomic environments.  A
configuration hands over a whole bundle of environments at once, so the gain
from calculating it is how much it improves the coverage of *every* environment
in the ensemble, not how far its own average sits from the others.  That is the
right objective when what you will fit afterwards is a per-atom quantity.

**stratified** — a share of every composition level, at least one each.  Knows
the composition but nothing about the environments within it.

**random** — uniform over the ensemble.  The control: if it ties with coverage
on your system, the cleverness is not buying anything and you should say so.

**degeneracy** — drawn without replacement with probability proportional to
degeneracy, the same exponential race ``genersod``'s ``-choose random`` uses.  A
configuration standing for more microstates carries more weight in an ensemble
average.

Stopping at a coverage target
-----------------------------

A budget answers "how much DFT can I afford"; it does not answer "is that
enough".  ``-coverage`` asks the second question directly:

.. code-block:: bash

   sod_mace_confselect.sh -elements Li -coverage 0.80 -n 100

which reads as *cover 80 % of the Li environments, but never calculate more than
100 configurations* — the greedy stops at whichever comes first, and says which
it was.

Coverage is measured against what the selection can achieve on this ensemble:

.. code-block:: text

   coverage(S) = 1 - F(S) / F(S_start)

``F`` is the facility-location objective above.  It is zero when every
configuration has been calculated, because then every atom covers itself, and
most negative at the start — so the expression runs from 0 to 1 with no
threshold to pick.  80 % coverage therefore means *80 % of the improvement
available between calculating one configuration and calculating all of them*.

That is a statement about this ensemble rather than an absolute distance in
descriptor space, which is what makes it portable: the same 0.80 means something
comparable in a system whose environments are tightly clustered and in one whose
environments are spread out.  It also composes with ``-include``: the starting
point is whatever you required, so coverage scores what the selection *added*.

``-curve FILE`` writes the whole coverage-against-budget curve, one
``count coverage`` row per pick.  Because facility location is submodular the
curve is monotone and flattening, and where it flattens is where further
configurations are covering ground you already hold.

.. note::

   ``-coverage`` is a stopping rule for the ``coverage`` strategy and is refused
   with any other, rather than silently ignored: ``random`` and ``stratified``
   do not measure coverage, so there would be nothing for the target to mean.

How coverage is calculated
--------------------------

``coverage`` is a facility-location objective over per-atom descriptors,
optimised greedily.  It is worth knowing what it does, and what it does not,
measure.

**One environment is one atom.**  Every candidate atom gets a row from a frozen
MACE checkpoint:

.. code-block:: python

   calculator.get_descriptors(atoms, invariants_only=True)    # (n_atoms, D)

``D`` is 256 for ``medium-0b2``: the invariant node features of every
message-passing layer, concatenated.  They are invariant under rotation,
translation and permutation, so two atoms with the same neighbourhood get the
same row however the cell happens to be written.  Each row summarises the
neighbourhood out to the model's receptive field — the cutoff times the number
of message-passing layers, so 2 × 5 Å ≈ 10 Å for ``medium-0b2``.

The **full periodic structure** goes in, and the ``-elements`` filter is applied
to the rows afterwards — never by cutting a cluster out of the cell first.  An
atom of an element you did not name still shapes the environment of one you did,
through message passing; that is also why every element present must be
supported by the checkpoint, target or not.

The descriptors are read from the structure file ``-structure`` names, which is
the parent enumerated geometry.  That is what makes the whole selection cost no
DFT -- and it is the right input for a second reason: at selection time you have
no relaxed structures, and relaxing with the pretrained potential first would
make the selection a function of that model's own errors, the same entanglement
described under *Generating the reference data* in :doc:`finetune`.

.. important::

   **Which environments to cover** is the one decision that changes what the
   strategy means, and it follows from what the calculations will produce:

   * **Energies and forces**, to fine-tune a potential -- ``-elements all``,
     the default.  Every atom counts, because the potential has to be right on
     every atom.
   * **An atom-centred property of one element** -- an NMR shift, a core-level
     binding energy -- name that element.  Covering Sn environments is what a
     model of Sn shifts needs; the other species enter only as neighbours.

   With ``-elements`` omitted, be aware that the metric is dominated by whatever
   element is most numerous and most variable.  On a LiTa\ :sub:`2`\ PO\ :sub:`8`
   ensemble, oxygen is two thirds of the atoms and, once each element's mean is
   removed, spans an order of magnitude more of the descriptor space than Li, P
   or Ta -- so "cover the environments" is in practice "cover the O
   environments".  That is not a flaw for a potential, which must predict those
   O forces too, and O environments are themselves sensitive to the cation
   ordering.  It does mean the coverage of any one sublattice is indirect: on
   that ensemble an all-atom selection of 25 captured about two thirds of the
   Li-environment coverage that naming ``-elements Li`` would have bought, while
   still beating every one of 200 random draws.

**The distance.**  Each of the ``D`` dimensions is standardised globally, once,
across every candidate atom in the ensemble; the distance is then plain
Euclidean in that standardised space.  Standardising is not cosmetic — MACE
feature channels differ in scale by orders of magnitude, and without it a
handful of them would decide every comparison.

**The objective.**  Let *i* run over every candidate atom in the whole ensemble
— including atoms of configurations you have *not* selected — and let
``atoms(S)`` be the atoms of the selected configurations:

.. code-block:: text

   F(S) = - sum_i    min        || x_i - x_a ||
                  a in atoms(S)

In words: *how far is the ensemble's typical atomic environment from the nearest
environment you actually calculated?*  Maximising ``F`` minimises that distance.

This is a coverage function rather than a diversity one, and the difference is
practical.  It rewards *representing* the ensemble, not being spread out in it:
an outlying environment is picked only when nothing else is near it, and a
second configuration nearly identical to one already chosen gains almost
nothing.

**Configurations are the unit.**  You cannot buy one atom's worth of DFT — a
calculation hands over a whole cell at once — so each greedy step scores a
*configuration* by how much its whole bundle of environments improves the
coverage of every atom in the ensemble.  Anything required with ``-include`` is
folded into the coverage *before* the greedy loop starts, which is the mechanism
behind the "inside, not afterwards" point below.

**Why greedy is enough.**  Facility location is monotone and submodular, so the
greedy selection is guaranteed to be within a factor (1 − 1/e), about 63 %, of
the best possible subset of that size — which is otherwise a combinatorial
search.  Submodularity also means each successive pick can only gain less than
the one before, so the sequence of gains is a coverage-against-budget curve,
available for the whole range in a single pass and before any DFT.  Where it
flattens, further configurations are covering ground you already hold.

**Cost.**  The pairwise distances are computed in row chunks and reduced into
per-configuration minima as they go, so the ``N × N`` matrix is never held: peak
memory is the returned tables, ``configurations × N`` in float32, plus one
chunk.  For 4023 configurations of 18 Li atoms that is about 1.2 GB, where the
whole matrix would have been 21 GB.

The *arithmetic* is still quadratic in the number of candidate atoms ``N``, so
leaving ``-elements`` unset on a very large ensemble remains the expensive case —
it is now slow rather than impossible.  Extracting the descriptors is the slow
part in every ordinary case, which is what ``-cache`` is for.

**What it does not measure.**  Nothing here knows what you are going to fit.
That is the design — the same selection serves NMR shifts, binding energies and
potential fine-tuning alike — but it makes coverage a proxy: a region where the
model is already right is covered as eagerly as one where it fails.  Selecting
by where a model is actually *wrong* needs a model that has been fitted first,
which is a different tool and is not implemented.

Configurations you already know you want
----------------------------------------

Some configurations should be calculated whatever a strategy thinks.  The
composition **endmembers** are the standard case: they are one configuration
each, so including them costs almost nothing, and leaving them out makes any
model extrapolate to a composition it has never seen — which is exactly where
it will be least reliable, and, for a spectrum, where the lineshape is a single
narrow peak that a small error visibly moves.

.. code-block:: bash

   sod_mace_confselect.sh -fraction 0.10 -elements Sn -include endmembers

There are other reasons to require something: configurations you calculated
last year, or the composition an experimental spectrum was measured at.  The
same option covers them, and takes levels and individual configurations by name:

.. code-block:: bash

   -include endmembers,n01,n02,n14        # the ends, and one composition in
   -include n04/c07,n08/c22               # two specific configurations
   -include-file already_calculated.txt   # one per line; a previous CONFSELECT works

.. important::

   This is an option rather than a strategy, and it is applied **inside** the
   selection rather than by taking a union afterwards.  That matters more than
   it looks.  A strategy that does not know what you have already required will
   spend part of its budget covering ground the required configurations already
   cover; starting from them, coverage spends the whole remaining budget on what
   they *do not* reach.  Same number of calculations, strictly better selection.

   It is also why there is no ``extremes`` shorthand meaning "the outermost few
   levels".  How much budget that consumes depends entirely on the shape of the
   ensemble — in a 17-level pyrochlore series, three levels from one end is one
   configuration and from the other is nine.  ``endmembers`` is exactly two
   configurations, always; anything beyond that you ask for by name and can see
   the cost of.

If what you require does not fit in the budget, that is a contradiction and the
tool says so rather than quietly dropping some of it.

Output
------

A ``CONFSELECT`` file listing the chosen ``nXX/cYY`` names, and a
``confselect_manifest.json`` beside it recording the strategy, the seed, the
structure file, the element filter, the descriptor dimension, the per-level
counts and the full selection — so a selection can be traced and repeated.  The
manifest is written next to the selection rather than in the working directory,
so that ``-out runs/CONFSELECT`` keeps the pair together.

Nothing is written into the configuration directories.  The run also prints the
command that generates exactly the chosen configurations — one per level it
selected from, since ``genersod`` chooses within a level — and the step that
follows:

.. code-block:: text

   Chose 5 of 22 configurations (22.7%) by coverage.
     n04: 5 of 22

   To generate just these, from SODPROJECT:
     sod_gener.sh -choose 2 7 13 20 21

   Then calculate them, and fine-tune a potential on the result:
     sod_mace_finetune.sh scan

A selection spanning several levels prints one ``cd``-scoped line each:

.. code-block:: text

   To generate just these, from SODPROJECT:
     (cd n01 && sod_gener.sh -choose 2 3)
     (cd n02 && sod_gener.sh -choose 1 2 3 4)

Re-running, and resuming
------------------------

A selection costs a descriptor pass over every candidate, so running the same
command twice is a *resume* rather than a repeat: the existing selection is
reported as already done and returned, without loading a model.  The rule is the
one ``sod_mace_trainlocal.sh`` uses and is described under
:ref:`trainlocal`: the manifest records a ``run_signature`` — the project, the
levels, the budget, the strategy, the seed, the element filter, the structure
file and the include list — and a later call compares its own against it.  The
same arguments return the existing selection; different ones are refused, naming
what differs, because a selection made at another budget or seed is a different
selection.  ``-force`` replaces it either way.

``-cache`` is the other half of not paying twice, and answers the other
question.  Resuming covers an *identical* rerun; the cache covers a *different*
one, storing the descriptors so that a rerun at another budget, or with another
strategy or seed, skips the expensive part and re-selects in seconds.  Use both:
``-cache`` while you are exploring the budget, and the resume behaviour so a
driver script can be re-run without thinking about it.

A ``CONFSELECT`` with no manifest beside it is not recognised as this tool's own
work and is never overwritten on a guess, and a coverage curve asked for now but
not written then cannot be recovered without redoing the pass, so that is
refused rather than silently left missing.

From Python
-----------

``sod_mace_confselect.sh`` is a command-line skin
(``pysod/cli/mace_confselect.py``) over one importable workflow:

.. code-block:: python

   from pysod.mace import confselect

   chosen = confselect.select("/path/to/SODPROJECT", fraction=0.10,
                              elements=["Sn"], include=["endmembers"])
   chosen.configurations         # ['n01/c2', 'n02/c7', ...]
   chosen.coverage_reached       # what that budget bought
   chosen.indices_by_level()     # {'n01': [2], 'n02': [7], ...}

``indices_by_level()`` is what ``sod_gener.sh -choose`` takes, per level.  The
second argument is the levels: omit it for every ``nXX/`` in the project, or
pass a list to restrict the selection.  The settings file is a command-line
feature — a Python caller passes its arguments as arguments, and nothing is read
from ``mace_confselect_settings.yaml`` behind a notebook's back.

What to expect, and what to check
---------------------------------

.. note::

   Selection strategies are worth comparing on your own system before trusting
   one.  Run ``random`` at the same budget and see whether the difference is
   real: on a system whose environments are not clustered, it may not be.

Two honest limits.  The selection is only as good as the descriptors: it covers
the space MACE sees, which extends about 10 Å, so it cannot know about anything
your property depends on beyond that.  And a budget chosen this way is still a
budget — covering the environment space well does not make a model trained on 5%
of an ensemble as good as one trained on all of it, it makes it as good as that
budget allows.
