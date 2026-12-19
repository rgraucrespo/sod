.. _vasp_nmr:

NMR chemical shifts from VASP
=============================

``sod_mace_trainlocal.sh`` learns a per-atom property from sparse DFT labels in
``cYY/ATOMDATA``.  ``sod_vasp_nmr.sh`` produces those labels from a VASP
calculation with ``LCHIMAG = .TRUE.``, closing the last gap between a DFT NMR
run and an ensemble-averaged spectrum:

.. code-block:: bash

   sod_vasp_nmr.sh -show ref_LiCl/OUTCAR             # sigma for the standard
   sod_vasp_nmr.sh -element Li -reference 90.9856    # label the configurations
   sod_mace_trainlocal.sh train -elements Li         # learn the rest
   sod_atomdata2peaks.sh                             # nXX/PEAKS
   sod_p2s.sh                                        # SPECTRA, XSPEC
   sod_stat.sh                                       # ave_spectra.dat

It needs no machine-learning stack — text in, text out, any Python 3.

The reference shielding
-----------------------

VASP reports an absolute isotropic shielding ``sigma``; experiment reports a
shift ``delta``.  The two are related by a reference compound:

.. code-block:: text

   delta = sigma_ref - sigma

``-reference`` is that ``sigma_ref``, and it must come from a calculation with
the **same PAW datasets, cutoff and LCHIMAG settings** as the configurations.  A
shift is a difference of two shieldings; computed in two different setups it is
a difference of two unrelated numbers.  So run the standard yourself and read
its value:

.. code-block:: bash

   sod_vasp_nmr.sh -show ref_LiCl/OUTCAR

which prints every ion's shielding and says which G=0 convention it used.
``-show`` is the one mode that does not need to be inside a SODPROJECT, because
a reference compound is by definition calculated outside the project it
references.

.. note::

   VASP reports the isotropic shielding twice, excluding and including the
   ``G=0`` term — the macroscopic shape contribution.  The tool takes the
   including-G=0 value by default and ``-nog0`` takes the other.  Either is
   defensible; using **the same one** for the reference and the configurations
   is not optional.

   The values are read from the CSA tensor block rather than from the orbital
   contribution above it, because that block already includes the isotropic core
   term.  For a PAW with the relevant core states frozen that term is large — a
   thousand ppm for chlorine — and omitting it would be wrong by exactly it.

   VASP 6.6 writes per-ion shielding summaries; VASP 6.4.3 and earlier write
   separate valence-only and valence-and-core CSA tables and print the opposite
   isotropic sign. The tool understands both layouts and returns the same
   shielding convention, taking the legacy valence-and-core table. It refuses
   a legacy OUTCAR with only the valence-only table, since that would omit the
   core term from the referenced shift. ``span`` and ``skew`` are reported as
   printed; only isotropic shielding has been cross-checked between versions.

Atom order, and why it is checked rather than assumed
------------------------------------------------------

This is the part that can go quietly wrong.

``ATOMDATA`` indices refer to the atom order of the **structure file SOD wrote**.
VASP's POSCAR is in a different order: its format requires one count per element,
so ``sw_write_poscar`` regroups the atoms by species, while ``sw_write_cif_p1``
keeps the order ``genersod`` built.  Ion 1 in the OUTCAR is therefore usually not
atom 1 in the CIF.

Attaching shifts by ion number would put every value on the wrong atom.  Nothing
would crash; the spectrum would simply be wrong, and would look fine.

So the mapping is derived from **positions**, not from the grouping rule: each
VASP ion is matched to the structure atom sharing its fractional coordinates
under the minimum-image convention, and a match that is missing or not unique is
an error rather than a guess.

.. important::

   Checking elements would not be enough.  The failure that matters most —
   atoms of a single element permuted among themselves — passes an element check
   perfectly, and is exactly the permutation that destroys a per-site property.
   Matching positions catches it; nothing cheaper does.

Match against the **input** POSCAR, not the CONTCAR: after a relaxation the
positions have moved, and the mapping is about identity, not geometry.  VASP
keeps ion order fixed throughout a run, so the input geometry is the right thing
to compare.

Sparse by design
----------------

Only configurations that actually have an OUTCAR are labelled; the rest are left
alone and counted in the summary.  That is the premise of the whole per-atom
chain — calculate a well-chosen few, learn the rest — so a partially calculated
level is the normal case here, not an error.

Everything is read and validated before anything is written, so a malformed
OUTCAR half way through a level cannot leave it partly labelled.  Existing files
are never overwritten without ``-force``.

Options
-------

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Option
     - Meaning
   * - ``-element SYMBOL``
     - Element whose shifts to write, e.g. ``Li``.  One element per file: a
       target with two nuclear scales in it is not something to regress.
   * - ``-reference PPM``
     - Isotropic shielding of the reference compound, same settings.
   * - ``-show [OUTCAR]``
     - Print the shieldings in one OUTCAR and stop.  Needs no project.
   * - ``-nog0``
     - Use the shielding excluding the ``G=0`` term.
   * - ``-outcar NAME``
     - NMR output filename in each ``cYY/`` (default: ``OUTCAR``).
   * - ``-poscar NAME``
     - VASP input geometry, used for the ion-to-atom map (default: ``POSCAR``).
   * - ``-structure NAME``
     - Structure whose atom order the indices refer to
       (default: ``configuration.cif``).
   * - ``-out NAME``
     - Output filename (default: ``ATOMDATA``).
   * - ``-level nXX``
     - This level only.
   * - ``-force``
     - Overwrite existing files.
   * - ``-q``
     - Only report errors.
