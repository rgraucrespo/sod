"""Readers for the output of the calculators SOD drives.

Today this holds one thing: NMR chemical shieldings out of a VASP ``OUTCAR``.
It is the seed of the subpackage the repository's ``TODO.md`` describes -- the extraction
logic that lives as awk inside ``bin/sod_*_ener.sh`` belongs here eventually,
along with the VASP relaxation-trajectory reading currently inside
``pysod/mace/finetune/data.py``.

Nothing here is moved yet.  A reader arrives when something needs it, so that
the subpackage grows against real use rather than as a refactor.
"""
