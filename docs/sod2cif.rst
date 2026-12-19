.. _sod2cif:

The average structure
=====================

:doc:`thermodynamics` turns an ensemble into numbers — free energies, averaged
properties, spectra.  ``sod_sod2cif.sh`` turns it back into a structure: the
ensemble-average crystal structure, written as a CIF with fractional
occupancies in the symmetry of the parent.  That is the object to put beside a
structure refined from diffraction.

.. code-block:: bash

   sod_sod2cif.sh                       # the infinite-T average: nothing needed
   sod_stat.sh                          # statsod writes probabilities.dat
   sod_sod2cif.sh -temperature 300      # then any temperature it evaluated

The infinite-temperature average is the default because it is the one that
costs nothing.  As :math:`T` grows the Boltzmann factors flatten until the
energies drop out altogether, and configuration :math:`m` is left carrying
:math:`\Omega_m / \sum\Omega` of the average — its degeneracy over their sum,
both of which ``ENSEMBLE`` already states.  So it is defined by the enumeration
alone: no energies, no ``statsod``, nothing calculated, and it is available the
moment ``sod_comb.sh`` has run.  It is also the ideal-mixing reference that
every finite temperature is measured against.

This shortcut is **canonical only**.  Grand canonically the weights are
:math:`\Omega \exp(-(E - \mu n)/kT)`, and the :math:`\mu n` term does not
vanish along with the energies: at fixed :math:`x` — which is what an ``INGC``
asks for — holding the composition as :math:`T \to \infty` leaves
:math:`\Omega(n,m)\,\lambda^n` with :math:`\lambda` solved so that
:math:`\langle n \rangle / N = x`.  That solve is ``gcstatsod``'s, so a
grand-canonical average always needs ``sod_gcstat.sh`` first, at every
temperature including the limit, and says so rather than falling back to
something cheaper.  On ``example04/x250`` the difference is not subtle:
``gcstatsod`` gives x = 0.250000 in the limit, and weighting by
:math:`\Omega` alone over n00–n08 would give x = 0.500000.

Which weights were used is recorded in the CIF, as ``_sod2cif_weights``
(``statsod``, ``gcstatsod`` or ``degeneracies``), because the three must never
be confused afterwards.  When ``probabilities.dat`` is there it is used even at infinite
temperature: one authority whenever there is an authority at all.  The two
agree to the precision ``statsod`` prints, which ``tests/sod2cif.py`` checks
rather than assumes.

Only a standard Python 3 is needed; no machine-learning stack, and
``SOD_PYTHON`` is honoured if ``python3`` is not the interpreter you want.

Two places, two ensembles
-------------------------

There are exactly two directories ``sod2cif`` can be run in, and each picks its
ensemble from where it stands:

.. list-table::
   :header-rows: 1
   :widths: 28 22 25 25

   * - Run from
     - Ensemble
     - Weights from
     - Composition
   * - ``nXX/``
     - canonical
     - ``sod_stat.sh``
     - fixed by the level
   * - a directory with an ``INGC``
     - grand-canonical
     - ``sod_gcstat.sh``
     - floats with T and μ

Anywhere else — ``SODPROJECT/`` included — it stops and names the two.  A third
mode would correspond to no ensemble, and "do something to everything" is not a
thermodynamic statement.

Which of the two applies is decided by what the directory **contains**, not by
what it is called: an ``INGC`` means grand-canonical, an ``ENSEMBLE`` means
canonical.  ``examples/example05`` has ``x250/``, ``x750/`` and
``test_gcstat/``, and all three are grand-canonical directories.

Usage
-----

.. code-block:: bash

   cd n04
   sod_sod2cif.sh                       # infinite T, straight after sod_comb.sh
   sod_stat.sh
   sod_sod2cif.sh -temperature 300

   cd ../x750
   sod_gcstat.sh
   sod_sod2cif.sh -temperature 300 1000 inf
   sod_sod2cif.sh -temperature 300 -o average.cif

With no ``-temperature`` it writes one CIF per temperature block in the file,
named ``average_300K.cif``, ``average_infT.cif`` and so on, in the directory it
was run in — or, when there is no ``probabilities.dat``, the
infinite-temperature one alone.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Option
     - Meaning
   * - ``-temperature T [T ...]``
     - Temperatures in K, or ``inf`` for the infinite-temperature limit.
       Default: every block in ``probabilities.dat``.
   * - ``-o PATH``
     - Write to this file.  Only valid for a single temperature.
   * - ``-occupancy-cutoff X``
     - Omit atom-site rows below occupancy ``X``.  Normalisation and
       composition are checked before anything is omitted.
   * - ``-force``
     - Overwrite an existing output CIF.
   * - ``-q``
     - Print only warnings and errors.

Options can also be set in a ``sod2cif_settings.yaml`` in the directory you run
in (taking priority) or in ``SODPROJECT/``, with the option names without the
dash.

What is being averaged
----------------------

A configuration in ``ENSEMBLE`` is a *representative* of a whole orbit of
symmetry-equivalent configurations — that is what its degeneracy counts.  Its
substituents sit on particular sites; its symmetry equivalents put them on other
sites of the same orbit.  A correct average therefore has three parts:

1. **Orbit averaging within each representative.**  Reading the stored
   representative literally would report a substituent fully occupying one site
   of an orbit and absent from the rest.
2. **Degeneracy-weighted Boltzmann averaging between representatives**, with

   .. math::

      P_i(T) = \\frac{g_i \\exp[-\\beta(E_i - E_\\mathrm{min})]}
                    {\\sum_j g_j \\exp[-\\beta(E_j - E_\\mathrm{min})]}

3. **Expression in the parent symmetry**, which is what makes the output a
   crystal structure rather than a supercell snapshot.

Dropping any one of the three gives an answer that normalises, conserves
composition, and is wrong.

Because the supercell symmetry group acts transitively on each orbit, every site
in one crystallographic orbit ends up with the same occupancy.  The output
therefore carries one number per orbit, written as several species sharing a
coordinate — how CIF expresses a mixed site:

.. code-block:: text

   Al1      Al      0.125000    0.125000    0.125000   0.499985
   Fe1      Fe      0.125000    0.125000    0.125000   0.500015

A vacancy gets no row at all, so the rows on a partly vacant site deliberately
sum to less than one.

Looking at it
-------------

A CIF opens in any structure viewer, and for a mixed site that is the point:
VESTA and its kind draw a partially occupied site as a pie.  The same picture
without leaving a notebook:

.. code-block:: python

   from pysod import plot, sod2cif

   average = sod2cif.average(project / "n04", 900.0)
   plot.average_structure(average, axis="c")

One panel per layer of constant *z*, each mixed site a pie sized by its
occupancies, and an unfilled arc where a vacancy is.  Drawing such a site as
whichever species has the larger share is the mistake the figure exists to
avoid, so the wedges come from the occupancies themselves rather than from a
rounded label: a site 0.499 Al is visibly not half.

Layers rather than one projection, because projecting a three-dimensional cell
puts atoms on top of each other — in a perovskite the A site and the equatorial
oxygen coincide viewed down **c**.  ``examples/example04/mixing_enthalpy.ipynb``
uses both of these at x = 0.5.

Rotatable, in three dimensions:

.. code-block:: python

   figure = plot.average_structure_3d(average)
   figure.show(renderer="notebook")

Each site is a sphere, a mixed site cut into azimuthal wedges, so the fraction
of the surface visible from any direction is that species' occupancy.  A
vacancy is left as a gap in the sphere rather than filled with anything.

This is drawn rather than handed to a structure viewer because the obvious
candidate does not work.  Crystal Toolkit renders partial occupancy properly,
but its Jupyter integration is a JupyterLab 3 extension and does not build
against JupyterLab 4.  Plotly's ``notebook`` renderer embeds its own javascript
in the cell output and needs no extension — at the cost of a few megabytes per
saved output, which is one more reason the notebooks are committed without
them.  Note that the renderer also needs ``nbformat`` in the *kernel*
environment, not only in the server's.

``pysod.plot`` is the one part of the package that needs plotting libraries
(``pip install "pysod[plots]"`` brings matplotlib and plotly); nothing else
imports them.

What it cannot tell you
-----------------------

The result is a **one-body average**.  It reproduces average occupancies and
nothing about how substituents are correlated with one another: two ensembles
with quite different short-range order give the same CIF if their site
occupancies agree.  That is expected, and it is the reason the file is the right
thing to compare with a diffraction refinement and the wrong thing to reason
about clustering with.

It also carries no correlation between *sites and geometry*: the averaged
coordinates below are a one-body average in the same sense, so a local
distortion that follows a particular substituent appears only through the
spread, never through the mean.

.. _averaged-geometry:

The cell and the coordinates
----------------------------

When the configurations have been **relaxed**, their cells and coordinates are
averaged as well, over the same weights, and the CIF carries the result instead
of the parent's geometry.  Which of three cases a project is in is decided from
the structure files themselves, not from a flag or the calculator's name:

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - What the relaxations did
     - What the CIF carries
   * - nothing (enumeration only)
     - occupancies; cell and coordinates are the parent's
   * - relaxed the atoms at fixed cell
     - occupancies and averaged coordinates
   * - relaxed the atoms and the cell
     - occupancies, averaged coordinates and averaged cell

``-geometry off`` averages the occupancies alone.  The geometry is read from
``nXX/cYY/relaxed.cif``, ``relaxed_POSCAR`` or ``CONTCAR``, whichever is
present, and ``-relaxed NAME`` names a different file::

   sod_mace_run.sh -relax -relaxcell      # or a calculator, relaxed
   sod_stat.sh
   sod_sod2cif.sh -temperature 900        # cell and coordinates averaged too

Why it is not a plain mean
~~~~~~~~~~~~~~~~~~~~~~~~~~

A relaxed configuration has **lower symmetry than the parent**.  In
``example04``, configuration 1 of ``n04`` relaxes to a = 7.7616,
b = c = 7.7559 Å -- tetragonal, inside a cubic ensemble.  ``ENSEMBLE``
stores one representative per symmetry orbit, so averaging the representatives
as they stand would inherit their arbitrary orientation within the orbit.

The energy landscape has the parent's symmetry, so every member of an orbit is
the image of the representative under the operator that maps one to the other,
and averaging over the orbit is exactly symmetrising the representative's own
value over the group:

.. math::

   \hat{f} \;=\; \frac{1}{|G|} \sum_{R \in G} R \cdot f(m)

applied to the cell as a metric tensor (:math:`R^\mathsf{T} G R`) and to the
coordinates as displacements from the parent's positions, taken with the
minimum-image convention.  The group is the **supercell** group -- for an
anisotropic supercell ``combsod`` drops the operators that mix axes with
unequal multipliers, and the degeneracies were counted with what is left.  The
averaged cell therefore accepts the parent's operators exactly, which the tool
checks rather than assumes.

Sites that cannot move
~~~~~~~~~~~~~~~~~~~~~~

The displacement is then projected onto what each site's own symmetry allows.
Every site of a cubic perovskite is at a special position that allows **no**
displacement, so the averaged coordinates are the parent's however far the
individual configurations distorted -- a result, not a failure, and the tool
reports the magnitude it projected away rather than hiding it::

     site 1 cannot move: its site symmetry (order 48) allows no
           displacement, so the 7.05e-06 its configurations averaged to is what
           its own symmetry orbit cancels

A site with a free coordinate -- pyrochlore's 48f oxygen, spinel's 32e -- does
move, and the projection keeps exactly the component its symmetry allows.

The spread, as displacement parameters
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The atoms did move; they moved in symmetry-related directions that cancel in
the mean.  What survives is the second moment, and it is written as
``_atom_site_U_iso_or_equiv`` with an ``_atom_site_aniso_U_ij`` loop for the
sites whose symmetry allows anisotropy -- decided from the tensor itself, so a
cubic site needs no block and a 4/mmm site gets one.  For example04's x = 0.5
perovskite::

     La1      La      0.000000  0.000000  0.000000   1.000000   0.000239 Uiso
     Al1      Al      0.500000  0.500000  0.500000   0.500000   0.000000 Uiso
     Fe1      Fe      0.500000  0.500000  0.500000   0.500000   0.000000 Uiso
     O1       O       0.500000  0.500000  0.000000   1.000000   0.000696 Uani

The B cations sit on an inversion centre in every configuration and never move.
The oxygen moves only along the B--O--B axis (U\ :sub:`33` = 0.0021 Å\
:sup:`2`, U\ :sub:`11` = U\ :sub:`22` = 0), which is the octahedron breathing
as the smaller Al replaces the larger Fe.

.. important::

   These are **static** disorder, not thermal motion: the width of the
   distribution of positions the ensemble puts each site in, at the
   temperature the average was taken.  No CIF tag distinguishes the two, so the
   file says it in a comment.  A refinement absorbs exactly this into its own
   ADPs, which is the comparison they are for -- but adding a vibrational
   calculation's ADPs to these would be double counting only if the
   vibrational one was computed in the disordered average structure.

   One tensor per site, not per species.  The average is one-body in geometry
   as it is in occupancy, so what is known is the spread at a site and not how
   it divides between the species sharing it.

Coverage is all or nothing.  A level where only some configurations have a
relaxed structure is refused: leaving one out does not leave a gap in the
average, it hands that configuration's weight to the others, which is a
different ensemble.  The atom order is verified too, against the species the
``ENSEMBLE`` puts on each site, because a structure read in a different order
would attach every displacement to the wrong atom and still look like a
structure.  ``sw_write_cif_p1`` writes atoms in site order and
``sw_write_poscar`` groups them by species, so the two formats are matched
differently and both are checked.

Short-range order remains outside all of this, for the reason above.

When the answer is more than the composition
--------------------------------------------

**Canonically**, if every substituted site of a target lies in a **single**
symmetry orbit, the occupancy of that orbit is the composition — at every
temperature.  The Boltzmann weights cancel, and the CIF restates what the
``INSOD`` already said.
Most projects are of this kind, and the tool says so rather than letting the
output look more informative than it is::

     note: every target has one symmetry orbit, so these occupancies are
           the composition at any temperature.

The tool earns its keep when substituents can partition between **two or more**
orbits.  That happens when a project has several substitution targets, or when
one target's sites split across Wyckoff positions.

``example02`` is the second kind: Al/Fe in magnetite, whose 24 Fe sites are the
8 tetrahedral (8a) and 16 octahedral (16d) sites of the spinel structure.  How
the Al divides between them is the inversion, it depends on temperature, and it
is exactly what the average structure reports:

.. code-block:: text

    > n04 at 300 K  ->  n04/average_300K.cif
        97 inequivalent configurations, 10626 in the full space (enumerated)
        Fe site 1 (8 sites): Al 0.499985   Fe 0.500015
        Fe site 2 (16 sites): Al 0.000007   Fe 0.999993

    > n04 at infinite T  ->  n04/average_infT.cif
        Fe site 1 (8 sites): Al 0.166667   Fe 0.833333
        Fe site 2 (16 sites): Al 0.166667   Fe 0.833333

At infinite temperature both orbits reach 4/24, the random distribution; at low
temperature the Al collects on whichever sublattice the energies prefer.

``example02/n16`` is the same thing with real energies and at the composition
where it has a name.  16 Al on the 24 cation sites is Fe\ :sub:`8`\ Al\
:sub:`16`\ O\ :sub:`32`, eight formula units of FeAl\ :sub:`2`\ O\ :sub:`4`,
and the Al occupancy of the 8a orbit *is* the spinel inversion parameter.  With
MACE energies for all 4222 configurations:

.. code-block:: text

          T      x (Al on 8a)     Al on 16d
        0 K            0.0000        1.0000
      700 K            0.0007        0.9996
     1100 K            0.0265        0.9867
     1500 K            0.1390        0.9305
     2000 K            0.3215        0.8393
   T -> inf            0.6667        0.6667

The ground state is the normal spinel -- the unique arrangement with no Al on
any tetrahedral site, found rather than assumed -- and the first excitation
costs 0.539 eV, which is why nothing happens below 500 K.
``examples/example02/cation_inversion.ipynb`` runs the whole of it, including
the averaged oxygen ``u`` parameter (0.254 in the parent, 0.2654 averaged at
1100 K) and the cell (8.4 Å in the parent, 8.2477 Å averaged), which are the
two geometric numbers a refinement of a real spinel reports.

The grand-canonical ensemble removes the caveat
-----------------------------------------------

Everything above is about the canonical ensemble, where the substituent count
is fixed and a single orbit therefore has nothing to say.  Grand canonically
:math:`\langle n \rangle` floats with temperature and chemical potential, so
**even a single-orbit system gives a real occupancy** — which is exactly what a
non-stoichiometric sample looks like refined from diffraction.

``example05`` has one orbit (Zr/Sn on the pyrochlore B site).  Canonically its
average structure is the composition and nothing else.  At fixed μ:

.. code-block:: text

    > x750 at 300 K, grand-canonical over n10..n16
        mu = 750.45000000 eV, x = 0.85975395, <n> = 13.756063 substituents
        Sn site 2 (16 sites): Zr 0.859754   Sn 0.140246

    > x750 at 1000 K, grand-canonical over n10..n16
        mu = 750.45000000 eV, x = 0.70026492, <n> = 11.204239 substituents
        Sn site 2 (16 sites): Zr 0.700265   Sn 0.299735

so ``informative`` is always true in this mode.

If the ``INGC`` pins ``x`` rather than ``mu``, ``gcstatsod`` solves for the μ
that delivers it and prints both.  The averaged occupancies must then come back
to that same ``x``: a comparison between two independent computations, reported
in ``diagnostics["composition_vs_gcstatsod"]``, rather than the internal
consistency check the canonical composition test amounts to.

Every level in the ``INGC`` range takes part, and every one of them must have an
``ENSEMBLE``: ``gcstatsod`` required them all, and a missing level is an error
rather than a quietly smaller ensemble.

Where the temperatures come from
--------------------------------

``sod2cif`` reads the ensemble weights ``statsod`` already computed, in
``nXX/probabilities.dat``, rather than recomputing the Boltzmann average.  The
temperatures available are therefore the ones in ``TEMPERATURES``.  Asking for
another is an error naming the ones that exist, not an interpolation of
something nothing evaluated:

.. code-block:: text

   Error: probabilities.dat holds no block for 600 K. It has: 0, 300, 1000
   (and the infinite-temperature limit). Add the temperature to TEMPERATURES
   and rerun sod_stat.sh.

A Metropolis-sampled ``ENSEMBLE`` works too: ``statsod`` weights one by
:math:`\\Omega/\\sum\\Omega` at the sampling temperature and records that in the
file, and ``sod2cif`` passes the fact on as a warning so the temperature of the
result is never in doubt.

Two situations produce a warning rather than a silent answer.  A
``probabilities.dat`` older than the ``ENERGIES`` beside it was computed from
different numbers, and is reported as stale.  Older files can assign all the weight at 0 K
to the first of several tied minima. The tool warns and follows the weights
in the file. Rerun ``sod_stat.sh`` to share the weight by degeneracy.

From Python
-----------

The workflow returns an object and writes nothing until asked, so a notebook can
sweep temperature without producing files:

.. code-block:: python

   from pysod import sod2cif

   for temperature in (300, 600, 900, 1200):
       result = sod2cif.average("n04", temperature)
       tetrahedral, octahedral = result.orbits
       print(temperature, tetrahedral.occupancies["Al"], octahedral.occupancies["Al"])

   sod2cif.write(sod2cif.average("n04", 300), "average_300K.cif")

``average`` returns an ``Average`` carrying the per-orbit occupancies, the
temperature, the configuration counts, any warnings, and a ``diagnostics``
mapping with the occupancy and composition errors.  ``informative`` is ``False``
for the single-orbit case described above.
