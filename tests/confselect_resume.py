"""Selecting configurations: an identical rerun resumes, a different one is refused.

Choosing a subset costs a descriptor pass over the whole candidate set, so a
rerun of the same selection should cost nothing -- and must not quietly serve a
*different* selection as this one.  The rule is the shared signature comparison
in ``pysod.paths``; what is tested here is the argument list this tool puts into
it, which is what decides whether two calls are the same work.

The budget arithmetic is checked in ``confselect_strategies.py``; nothing here
runs a model.
"""
import json
import pathlib
import sys
import tempfile

sys.path.insert(0, sys.argv[1])
import pysod.mace.confselect as C  # noqa: E402
from pysod.paths import SodLayoutError  # noqa: E402

CONFIGS = ("n02/c1", "n02/c3", "n04/c08", "n04/c10")
CANDIDATES = 15

ARGUMENTS = dict(
    structure="configuration.cif", format="cif", elements=None,
    strategy="coverage", seed=42, n=4, fraction=None, coverage=None,
    include=[], curve=False,
)

CALL = dict(n=4, strategy="coverage", seed=42, say=lambda *_: None)


def project(directory: pathlib.Path):
    root = directory / "SODPROJECT"
    for rel in CONFIGS:
        (root / rel).mkdir(parents=True)
    (root / "INSOD").write_text("# only the FILER value is read here\n0\n")
    (root / "SGO").write_text("1\n")
    return root, [root / "n02", root / "n04"]


def finished_selection(root, out, levels, *, signature=True, **overrides):
    """What a completed selection leaves behind: the list and its manifest."""
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        "# configurations chosen by sod_mace_confselect.sh\n"
        "# strategy: coverage   seed: 42\n"
        f"# {len(CONFIGS)} of {CANDIDATES} candidates\n"
        + "\n".join(CONFIGS) + "\n"
    )
    manifest = {
        "root": str(root),
        "levels": [level.name for level in levels],
        "structure": {"filename": "configuration.cif", "format": "cif"},
        "elements": None,
        "strategy": "coverage",
        "included": [],
        "seed": 42,
        "budget": len(CONFIGS),
        "budget_cap": 4,
        "coverage_target": None,
        "coverage_reached": 0.5640,
        "candidates": CANDIDATES,
        "descriptor_atoms": 960,
        "descriptor_dim": 256,
        "per_level": {"n02": {"selected": 2, "candidates": 3},
                      "n04": {"selected": 2, "candidates": 12}},
        "selected": list(CONFIGS),
    }
    if signature:
        manifest["run_signature"] = C.signature_of(
            root, levels, **{**ARGUMENTS, **overrides}
        )
    (out.parent / C.MANIFEST_FILE).write_text(json.dumps(manifest, indent=2) + "\n")


def refusal(root, levels, out, **overrides) -> str:
    try:
        C.select(root, levels, out=out, **{**CALL, **overrides})
    except (SodLayoutError, ValueError) as exc:
        return str(exc)
    raise SystemExit(f"select() did not refuse: {overrides}")


with tempfile.TemporaryDirectory() as directory:
    directory = pathlib.Path(directory)
    root, levels = project(directory)
    out = root / C.SELECTION_FILE
    finished_selection(root, out, levels)

    # 1. The same selection: returned from the manifest, nothing recomputed.
    chosen = C.select(root, levels, out=out, **CALL)
    if not chosen.reused:
        raise SystemExit("an identical selection was not reused")
    if chosen.configurations != list(CONFIGS):
        raise SystemExit(f"wrong configurations on reuse: {chosen.configurations}")
    if chosen.candidates != CANDIDATES or chosen.coverage_reached != 0.5640:
        raise SystemExit("the manifest was not read back faithfully")
    if chosen.per_level["n04"]["candidates"] != 12:
        raise SystemExit("per-level counts were not read back")

    # The point of a selection is the command it implies, so the indices have to
    # survive the round trip -- including the cYY zero padding, which varies with
    # the configuration count and is not part of the index.
    if chosen.indices_by_level() != {"n02": [1, 3], "n04": [8, 10]}:
        raise SystemExit(f"wrong -choose indices: {chosen.indices_by_level()}")

    # 2. A different selection in the same place: refused, and told what differs.
    for option, value in (
        ("n", 5), ("seed", 7), ("strategy", "random"), ("coverage", 0.9),
        ("include", "endmembers"), ("elements", ["Ni"]),
        ("structure", "relaxed.cif"),
    ):
        message = refusal(root, levels, out, **{option: value})
        if "already exists" not in message or "-force" not in message:
            raise SystemExit(f"[{option}] unclear refusal: {message}")

    # A budget given the other way round is the same budget expressed
    # differently, and is not the same run: 4 of 15 is not 0.27 of 15 by
    # construction, so it is compared as given rather than as a count.
    message = refusal(root, levels, out, n=None, fraction=0.27)
    if "already exists" not in message:
        raise SystemExit(f"a fraction budget was not compared: {message}")

    # 3. A different level selection is different work.
    message = refusal(root, levels[:1], out)
    if "already exists" not in message:
        raise SystemExit(f"a narrower level selection was not refused: {message}")

    # 4. A curve asked for now but not written then cannot be recovered without
    #    redoing the descriptor pass, so it is refused rather than left missing.
    curve = root / "curve.dat"
    finished_selection(root, out, levels, curve=True)
    message = refusal(root, levels, out, curve=str(curve))
    if "curve" not in message or "missing" not in message:
        raise SystemExit(f"a missing curve file was not noticed: {message}")
    curve.write_text("# configurations   coverage\n1  0.30\n2  0.45\n")
    chosen = C.select(root, levels, out=out, curve=str(curve), **CALL)
    if not chosen.reused or chosen.curve != [(1, 0.30), (2, 0.45)]:
        raise SystemExit(f"the curve was not read back on reuse: {chosen.curve}")

    # 5. A selection file with no manifest beside it is not recognisable as this
    #    tool's own work, so it is not overwritten on a guess.
    (out.parent / C.MANIFEST_FILE).unlink()
    message = refusal(root, levels, out)
    if "already exists" not in message:
        raise SystemExit(f"an unrecognised selection file was overwritten: {message}")

    # 6. A run from before signatures existed cannot be compared.
    finished_selection(root, out, levels, signature=False)
    message = refusal(root, levels, out)
    if "earlier version" not in message:
        raise SystemExit(f"an unsignatured selection was not refused clearly: {message}")

    # 7. A budget is not optional, and there is only one of it. Choosing "some"
    #    configurations means nothing, and n and fraction are two spellings of
    #    the same thing rather than two settings.
    fresh = root / "elsewhere" / "CONFSELECT"
    for arguments in ({}, {"n": 4, "fraction": 0.1}):
        try:
            C.select(root, levels, out=fresh, strategy="coverage",
                     say=lambda *_: None, **arguments)
        except ValueError as exc:
            if "exactly one" not in str(exc):
                raise SystemExit(f"unclear budget error: {exc}")
        else:
            raise SystemExit(f"a bad budget was accepted: {arguments or 'neither'}")

print("ok")
