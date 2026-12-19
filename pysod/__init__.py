"""Python tools for SOD.

The Fortran programs and the ``bin/sod_*.sh`` wrappers are the traditional way
to drive SOD, and they remain complete on their own.  This package is the other
face of the same thing: the pieces a workflow is made of, importable directly,
for the cases a shell script does not reach -- a notebook, a parameter sweep, an
orchestration script that would rather hold the ensemble in memory than on disk.

Layout follows what SOD does rather than which tool exists today:

    pysod.paths        SODPROJECT / nXX / cYY discovery
    pysod.structures   structures, sparse per-atom labels, content digests
    pysod.cell         lattice parameters and the CELL file
    pysod.cell2data    CELL into the DATA file statsod averages
    pysod.settings     the shared settings-file loader
    pysod.cif          reading a CIF with its occupancies and symmetry intact
    pysod.symmetry     symmetry operators, site orbits and the SGO file
    pysod.insod        writing INSOD
    pysod.cif2sod      a disordered CIF into a SOD project
    pysod.calculators  readers for calculator output
    pysod.thermo       reading statsod's thermodynamics.dat and ave_data.dat
    pysod.plot         drawing an average structure
    pysod.run          the compiled programs, through their wrappers
    pysod.sod2cif      the ensemble-average structure as a CIF
    pysod.cli          argparse skins over the workflows above
    pysod.mace         everything that needs a machine-learning potential

Anything MACE-specific lives under ``pysod.mace``; the modules beside it are
generic SOD and must stay that way, because everything beside them imports them
-- ``cell`` is read by a machine-learning relaxation and by a GULP output
reader alike, and the four stdlib-only modules (``paths``, ``structures``,
``cell``, ``settings``) are stdlib-only for that reason.
"""
