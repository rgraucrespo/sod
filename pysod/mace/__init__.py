"""SOD tools built on a MACE machine-learning potential.

    pysod.mace.run         energies and relaxation over a whole level
    pysod.mace.confselect   choose which configurations are worth calculating
    pysod.mace.trainlocal   learn a per-atom property from sparse DFT labels
    pysod.mace.finetune     fine-tune MACE on a study's own DFT relaxations

and the pieces they are built from:

    pysod.mace.backend      NVIDIA ALCHEMI batching and FIRE2 relaxation (run)
    pysod.mace.descriptors  frozen invariant descriptors (confselect, trainlocal)
    pysod.mace.selection    configuration-selection strategies
    pysod.mace.readout      per-element preprocessing, ridge, grouped assessment

Every one of these keeps its command line in ``pysod.cli`` (``mace_run``,
``mace_confselect``, ``mace_trainlocal``, ``mace_finetune``): the workflows take
arguments and return objects, so a notebook can run one without synthesising an
``argv``.

Every one of these is optional: nothing in the Fortran build or the shell
wrappers requires the Python stack they depend on.
"""
