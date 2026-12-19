"""Command-line skins over the workflows in :mod:`pysod`.

Everything here is argparse, settings-file merging and printing.  No workflow
logic lives in this package: a module here parses what the user typed, calls a
function that takes arguments and returns an object, and renders the result.
That separation is what lets a notebook run the same workflow without
synthesising an ``argv``.

    pysod.cli.cif2sod          sod_cif2sod.sh
    pysod.cli.sod2cif          sod_sod2cif.sh
    pysod.cli.vasp_nmr         sod_vasp_nmr.sh
    pysod.cli.mace_finetune    sod_mace_finetune.sh
    pysod.cli.mace_trainlocal  sod_mace_trainlocal.sh
    pysod.cli.mace_confselect  sod_mace_confselect.sh
    pysod.cli.atomdata2peaks   sod_atomdata2peaks.sh
    pysod.cli.mace_run         sod_mace_run.sh

Every tool that had a ``main()`` beside its workflow now has it here instead.
"""
