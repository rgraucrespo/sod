.. _cif2sod:

Starting from a CIF
===================

A SOD project begins with two files: an :doc:`INSOD <enumeration>` describing the
parent structure and what is substituted on it, and an ``SGO`` holding the space
group operators.  Both are usually written by hand from a structure you already
have as a CIF.

``sod_cif2sod.sh`` does that transcription, for the common case of a CIF that
already states the disorder: two atom sites sharing one position with fractional
occupancies, or a single site with occupancy below one.

.. code-block:: bash

   sod_cif2sod.sh disordered.cif -supercell 2 2 2
   sod_comb.sh

It writes ``INSOD`` and ``SGO`` and stops there, because the point at which to
read what was inferred is before anything expensive has been run.

Only a standard Python 3 is needed; no machine-learning stack, and ``SOD_PYTHON``
is honoured if ``python3`` is not the interpreter you want.

Usage
-----

.. code-block:: bash

   sod_cif2sod.sh x.cif -supercell 2 2 2
   sod_cif2sod.sh x.cif -supercell 2 2 2 -out SODPROJECT -filer 0
   sod_cif2sod.sh x.cif -supercell 3 1 1 -nearestx
   sod_cif2sod.sh x.cif -supercell 2 2 2 -substitute vacancy

Unlike the post-processing scripts, this one does not run inside a
``SODPROJECT/`` — it creates one, so it runs anywhere and writes where ``-out``
says.

.. list-table::
   :header-rows: 1
   :widths: 28 72

   * - Option
     - Meaning
   * - ``-supercell NA NB NC``
     - Supercell multipliers along **a**, **b** and **c**.  Required.
   * - ``-out DIR``
     - Where to write ``INSOD`` and ``SGO`` (default: the current directory).
   * - ``-substitute SYMBOL``
     - Which occupant of the disordered site is the substituted species: an
       element symbol, or ``vacancy``.  Default: the minority occupant.
   * - ``-primitive``
     - Reduce a centred cell to its primitive cell first, so ``-supercell``
       multiplies the primitive cell.
   * - ``-range``
     - Write ``nsubs`` as ``0:N`` instead of ``N``, so ``sod_comb.sh``
       enumerates every level up to the target.
   * - ``-nearestx``
     - Accept the nearest composition this supercell can express, instead of
       stopping when it cannot match the CIF's exactly.
   * - ``-filer N``
     - FILER value to write (default: ``-1``, enumeration only).  See
       :doc:`calculators`.
   * - ``-title TEXT``
     - Title line for the ``INSOD``.
   * - ``-sgo FILE``
     - Use this operator file instead of the CIF's own symmetry list.
   * - ``-block NAME``
     - Data block to read, for a CIF holding more than one.
   * - ``-force``
     - Overwrite an existing ``INSOD`` or ``SGO``.
   * - ``-q``
     - Only report errors.  Notes and warnings go to standard error and are not
       silenced: a composition that is only the nearest one, or a placeholder
       species, is a caveat the generated ``INSOD`` carries.

A typical run reports what it read before it writes anything:

.. code-block:: text

   Reading rocksalt.cif
     parent structure : 2 species (Mg O), 2 sites in the asymmetric unit
     symmetry         : 51 from the CIF's own list
     disordered site  : Ni / Mg, x(Ni) = 1/4 (0.25)
     supercell        : 2x2x2, 32 target sites
     substitutions    : 8 of 32 -> x = 1/4 (0.25)

The supercell and the composition
---------------------------------

The number worth checking is the substitution count, and it is the one thing
here that is not simply transcription.

The number of target sites is not written in the CIF.  It is the multiplicity
the space group generates from the listed position, times ``na*nb*nc`` — so
getting it wrong by a multiplicity gives an ``INSOD`` that reads perfectly well
and enumerates a different composition.  ``sod_cif2sod.sh`` therefore counts the
sites the way ``combsod`` does, applying the same operators with the same
tolerances, and the count it reports is the count ``combsod`` will find.

The composition is then treated as a rational number rather than a decimal.  A
CIF writes ``0.333`` for a third, and requiring ``x * N`` to be a whole number to
machine precision would reject a supercell that reproduces the composition
perfectly.  The occupancy is read as the simplest fraction consistent with the
precision the file was written to, so ``0.333`` becomes 1/3 and ``0.333000``
stays 333/1000.  The supercell matches exactly when the number of target sites is
a multiple of the denominator.

When it is not, the run stops and names supercells that would work:

.. code-block:: text

   Error: the 1x1x1 supercell has 4 target sites, which cannot express
   x = 1/5 (0.2): that needs a multiple of 5 sites. The nearest is 1/4 = x 0.25,
   off by 0.05.
     Supercells that do match exactly: 1x1x5 (20 sites, 4 substitutions);
     1x5x1 (20 sites, 4 substitutions); 5x1x1 (20 sites, 4 substitutions).
     Pass -nearestx to accept the nearest composition this supercell can express.

``-nearestx`` turns that error into a warning and takes the nearest count.  The
achieved composition is reported and recorded in a comment at the top of the
generated ``INSOD``, so a project built this way says on its face which
composition it actually models.

Choosing the supercell is still yours.  The tool tells you whether the one you
chose fits, and what the smallest multiples of it would be; it does not search
for a supercell on your behalf.

Primitive cells, and why the supercell shrinks
----------------------------------------------

A CIF of a centred structure is written in the conventional cell, but the cell
you usually want to build a supercell from is the primitive one.  ``-primitive``
reduces it first, so ``-supercell`` multiplies the primitive cell:

.. code-block:: bash

   sod_cif2sod.sh alpha-Li2TiO3.cif -primitive -range -supercell 3 3 3

For α-Li₂TiO₃ — rock salt, ``Fm-3m``, Li and Ti disordered over the cation site
at 2/3 : 1/3 — that is the difference between a 54-atom supercell and a 216-atom
one, and so between an enumeration that finishes and one that does not.

The reduction is derived rather than tabulated.  The centring vectors are the
symmetry operators whose rotation is the identity; a basis of the lattice they
generate together with the conventional cell edges is found by Hermite
reduction, then shortened to the shortest, most symmetric equivalent basis.  One
piece of code therefore handles F, I, C/A/B and R, and the operators are
transformed along with the cell: 192 become 48 for ``Fm-3m``, reproducing
``sgo/225_primitive.sgo`` exactly, and the derived cell is 60-degree rhombohedral
for F-centred cubic and 109.47-degree for I-centred, each system's own
convention.

.. note::

   Choosing the basis by *metric symmetry* — counting equal edges and equal
   angles — rather than by shortest edges alone is what makes this right in more
   than one system.  Several different bases span the same primitive lattice
   with equally short edges; only one of them displays the crystal's symmetry,
   and it is the one crystallographers write down.

Substitution counts and the recursive path
-------------------------------------------

``-range`` writes ``nsubs`` as ``0:N`` rather than ``N``, so ``sod_comb.sh``
walks every level from the parent up to the target.

This is a performance decision, not a bookkeeping one.  Given a bare count,
``combsod`` enumerates C(sites, N) configurations and reduces them; given a
range, it builds each level recursively from the inequivalent configurations of
the level below.  For the 27-site Li₂TiO₃ supercell the direct route means
C(27,9) = 4 686 825 configurations, while the recursive one reaches the same
4023 inequivalent configurations from n08's 1984 in about ten seconds.

The lower levels are not waste: they are a composition series, and
``-include endmembers`` in :doc:`confselect` uses them.

Which occupant substitutes
--------------------------

For a site shared by A and B, the minority occupant is the substituted species
and the majority is the parent — which is how the same physical problem is
written in every committed example.  ``-substitute`` names the other one instead;
the enumeration is then the complement, and equivalent.

A partially occupied site follows the same rule, with the vacancy as the second
occupant.  A mostly occupied site therefore has the vacancy as the substituted
species, written ``%A`` in ``newsymbol``: the parent structure is the fully
occupied compound and the vacancies are placed into it.  A mostly *vacant* site
gets the arrangement ``example07`` uses instead — an empty sublattice into which
the occupied sites are substituted.  ``-substitute <element>`` or
``-substitute vacancy`` names either one explicitly.

Where the SGO comes from
------------------------

The CIF's own ``_space_group_symop_operation_xyz`` loop (or the older
``_symmetry_equiv_pos_as_xyz``) is used when it is present, and that is the case
needing no guesswork: those operators are stated in the same setting as the
coordinates beside them.  A space group *number* is not enough on its own —
origin choice, monoclinic unique axis and the rhombohedral setting each give a
different valid operator set, which is why the ``sgo/`` library carries
``227_1`` and ``227_2``, ``015_b`` and ``015_c``.  A CIF with only a number falls
back to that library, and a message says which file was used.

``-sgo`` overrides both, and takes any file in the ``SGO`` format.

Whatever the source, the operators are checked against the cell.  A rotation
belongs to a lattice only if it preserves the metric, and an operator set for the
wrong setting of the right space group fails that test.  This is worth doing
because the failure is otherwise invisible: the resulting ``INSOD`` runs to
completion and enumerates a different crystal.

What it does not do
-------------------

One disordered sublattice with two occupants: A/B, or A/vacancy.  Multi-target,
multi-nary and molecular substitutions are all expressible in ``INSOD``, and none
of them are inferred here — a CIF carrying them is reported rather than half
converted, and the ``INSOD`` is written by hand as in :doc:`enumeration`.

A CIF is also refused, rather than guessed at, when it has three occupants on one
site, when two disordered sites have different compositions (a multi-target
problem), when it carries neither symmetry operators nor a space group number,
and when the operators do not fit the cell.

The species a target sits on
----------------------------

``sptarget`` in ``INSOD`` names a *species*, and every atom of that species is
substituted.  So the disordered site is given a species entry of its own.  If the
element that remains on it also occupies an ordered site elsewhere — octahedral
and tetrahedral iron, say — reusing the element symbol would silently make both
sublattices targets, so the parent species is given a placeholder label (``M``,
as in ``example03``) and a warning says so.

The placeholder is bookkeeping and never reaches an output file: ``genersod``
writes every target atom from ``newsymbol``, so the substituted sites get the
substituent's symbol and the rest get the remaining species' symbol.

Using it from Python
--------------------

The workflow is importable and writes nothing until asked — it returns a
``Conversion`` and produces files only when you tell it to:

.. code-block:: python

   from pysod import cif2sod

   conversion = cif2sod.convert("disordered.cif", (2, 2, 2), nearest_x=True)
   conversion.target_sites          # 32
   conversion.insod.nsubs           # [[8]]
   conversion.x_achieved            # Fraction(1, 4)
   conversion.warnings
   conversion.write("SODPROJECT")

The pieces it is built from are useful on their own: ``pysod.cif`` reads a CIF
with its occupancies and symmetry intact, ``pysod.symmetry`` parses and writes
``SGO`` and expands a structure the way ``combsod`` does, and ``pysod.insod``
writes an ``INSOD``.
