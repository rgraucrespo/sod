"""Resuming a MACE run: what counts as a configuration that is already done.

This is the one tool whose expensive work is per configuration rather than per
run, so resuming is not one decision but thousands.  Two things have to hold.
The file being continued must come from *this* calculation -- energies relaxed
at one fmax must never be mixed into a run at another -- and a configuration is
only done when everything the run owes it is already there, because half a
configuration's results are worth nothing and finding out at the end is worse
than paying for it now.

Nothing here loads a model: what is tested is the bookkeeping that decides what
a model would be asked to compute.
"""
import pathlib
import sys
import tempfile

sys.path.insert(0, sys.argv[1])
import pysod.mace.run as R  # noqa: E402

CIF = """data_test
_cell_length_a 4.0
_cell_length_b 4.0
_cell_length_c 4.0
_cell_angle_alpha 90.0
_cell_angle_beta 90.0
_cell_angle_gamma 90.0
_symmetry_space_group_name_H-M 'P 1'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Na1 Na 0.0 0.0 0.0 1.0
Cl1 Cl 0.5 0.5 0.5 1.0
"""

SINGLE = R.RunOptions(structure="configuration.cif")
RELAX = R.RunOptions(structure="configuration.cif", relax=True)


def level(directory: pathlib.Path, configurations=3) -> pathlib.Path:
    root = directory / "SODPROJECT"
    root.mkdir(parents=True)
    (root / "INSOD").write_text("# FILER\n0\n")
    (root / "SGO").write_text("1\n")
    out = root / "n02"
    for index in range(1, configurations + 1):
        config = out / f"c{index}"
        config.mkdir(parents=True)
        (config / "configuration.cif").write_text(CIF)
    (out / "ENSEMBLE").write_text(
        f"Enumerated ensemble: {configurations} configurations; "
        f"sum_degeneracies = {configurations}\n"
    )
    return out


def write_energies(where, options, indices, *, record=True):
    R.write_energies(
        where / R.ENERGIES_FILE,
        {index: -1.0 * index for index in indices},
        "MACE test, e3nn, float32, single-point",
        resume=R.resume_record(options, "configuration.cif", "cif",
                               R.sodpaths.config_dirs(where)) if record else None,
    )


def write_table(where, indices, *, variable_cell=False):
    results = {
        index: R.ResumedResult(
            index=index, initial_energy=-0.5 * index, final_energy=-1.0 * index,
            steps=7, final_fmax=0.01, converged=True,
            cell=[[4.0, 0, 0], [0, 4.0, 0], [0, 0, 4.0]] if variable_cell else None,
            initial_volume=64.0 if variable_cell else None,
            final_cell_force=0.001 if variable_cell else None,
            final_pressure=0.02 if variable_cell else None,
        )
        for index in indices
    }
    R.write_relaxation_table(where / R.RELAXATION_TABLE, results, variable_cell)


with tempfile.TemporaryDirectory() as directory:
    here = level(pathlib.Path(directory))

    # ── what makes two runs the same calculation ─────────────────────────────
    same = R.resume_record(SINGLE, "configuration.cif", "cif")
    for options in (
        R.RunOptions(structure="configuration.cif", batch=64),
        R.RunOptions(structure="configuration.cif", batchmode="refill"),
        R.RunOptions(structure="configuration.cif", device="cpu", cueq="off"),
        R.RunOptions(structure="configuration.cif", writerelaxed=False),
        R.RunOptions(structure="configuration.cif", lattice="cub"),
    ):
        if R.resume_record(options, "configuration.cif", "cif") != same:
            raise SystemExit(
                "a scheduling or output option changed the resume record: "
                f"{R.resume_record(options, 'configuration.cif', 'cif')}"
            )
    for options in (
        RELAX,
        R.RunOptions(structure="configuration.cif", relax=True, fmax=0.01),
        R.RunOptions(structure="configuration.cif", relax=True, maxsteps=500),
        R.RunOptions(structure="configuration.cif", relax=True, relaxcell=True),
        R.RunOptions(structure="configuration.cif", model="small-0b2"),
        R.RunOptions(structure="relaxed.cif"),
    ):
        if R.resume_record(options, options.structure, "cif") == same:
            raise SystemExit(f"a calculation-defining option was ignored: {options}")

    # ── a file is only continued when it is this calculation's ───────────────
    write_energies(here, SINGLE, [1, 2, 3])
    if R.resumable_energies(here, SINGLE, "configuration.cif", "cif") != {
        1: -1.0, 2: -2.0, 3: -3.0
    }:
        raise SystemExit("an identical calculation was not recognised")
    if R.resumable_energies(here, RELAX, "configuration.cif", "cif") is not None:
        raise SystemExit("single-point energies were offered to a relaxation run")

    structure = here / "c1" / "configuration.cif"
    structure.write_text(CIF.replace("0.5", "0.4"))
    assert R.resumable_energies(here, SINGLE, "configuration.cif", "cif") is None
    reasons = []
    assert R.plan_resume([here], "configuration.cif", "cif", SINGLE, say=reasons.append)[1]
    assert "configuration 1" in reasons[0]
    structure.write_text(CIF)
    checkpoint = here / "model.pt"
    checkpoint.write_bytes(b"one")
    custom = R.RunOptions(checkpoint=str(checkpoint))
    write_energies(here, custom, [1, 2])
    assert R.resumable_energies(here, custom, "configuration.cif", "cif")
    checkpoint.write_bytes(b"two")
    assert R.resumable_energies(here, custom, "configuration.cif", "cif") is None

    R.write_energies(here / "ENERGIES", {1: -1.0}, "legacy", resume={"version": 1})
    assert R.resumable_energies(here, SINGLE, "configuration.cif", "cif") is None
    write_energies(here, SINGLE, [1, 2, 3], record=False)
    if R.resumable_energies(here, SINGLE, "configuration.cif", "cif") is not None:
        raise SystemExit("a file with no resume record was continued on a guess")

    # The record travels through the file, and the rows are still the two
    # columns read_energies_file in src/ensemble_io.f90 reads.
    write_energies(here, SINGLE, [1, 2, 3])
    text = (here / R.ENERGIES_FILE).read_text().splitlines()
    if len([line for line in text if line.startswith("#")]) != 2:
        raise SystemExit(f"expected exactly two comment lines: {text[:3]}")
    if [line.split() for line in text if not line.startswith("#")] != [
        ["1", "-1.0000000000"], ["2", "-2.0000000000"], ["3", "-3.0000000000"]
    ]:
        raise SystemExit(f"the data rows changed shape: {text}")

    # ── a single-point run owes nothing but an energy ────────────────────────
    done, results, enthalpies = R.resume_level(
        here, SINGLE, "configuration.cif", "cif", {1: -1.0, 2: -2.0}
    )
    if sorted(done) != [1, 2] or results or enthalpies:
        raise SystemExit(f"single-point resume is not just energies: {done}, {results}")

    # An energy for a configuration whose directory has gone is not usable.
    done, _, _ = R.resume_level(
        here, SINGLE, "configuration.cif", "cif", {1: -1.0, 9: -9.0}
    )
    if sorted(done) != [1]:
        raise SystemExit("an energy for a missing cYY/ was resumed")

    # ── a relaxation owes a table row, and a structure under -writerelaxed ───
    write_table(here, [1, 2])                      # nothing for configuration 3
    for index in (1, 2, 3):
        (here / f"c{index}" / "relaxed.cif").write_text(CIF)
    done, results, _ = R.resume_level(
        here, RELAX, "configuration.cif", "cif", {1: -1.0, 2: -2.0, 3: -3.0}
    )
    if sorted(done) != [1, 2]:
        raise SystemExit(f"a configuration with no relaxation row was resumed: {done}")
    if results[1].steps != 7 or not results[1].converged:
        raise SystemExit("the relaxation row was not read back")

    (here / "c2" / "relaxed.cif").unlink()
    done, _, _ = R.resume_level(
        here, RELAX, "configuration.cif", "cif", {1: -1.0, 2: -2.0}
    )
    if sorted(done) != [1]:
        raise SystemExit("a configuration with no relaxed structure was resumed")

    # -writerelaxed no promises no structure, so its absence is not a gap.
    no_structures = R.RunOptions(structure="configuration.cif", relax=True,
                                 writerelaxed=False)
    done, _, _ = R.resume_level(
        here, no_structures, "configuration.cif", "cif", {1: -1.0, 2: -2.0}
    )
    if sorted(done) != [1, 2]:
        raise SystemExit("-writerelaxed no demanded a structure it never wrote")

    # ── under pressure, an enthalpy is owed too ──────────────────────────────
    pressed = R.RunOptions(structure="configuration.cif", relax=True,
                           relaxcell=True, pressure=5.0)
    (here / "c2" / "relaxed.cif").write_text(CIF)
    write_table(here, [1, 2], variable_cell=True)
    for empty in (False, True):
        if empty:
            (here / R.ENTHALPIES_FILE).touch()
        assert not R.resume_level(here, pressed, "configuration.cif", "cif", {1: -1.0})[0]
    blind_relax = R.RunOptions(relax=True, relaxcell=True, writerelaxed=False)
    done, rows, _ = R.resume_level(here, blind_relax, "configuration.cif", "cif", {1: -1.0})
    assert done and rows[1].cell is None
    R.write_relaxation_table(here / "copy.dat", rows, True)
    assert R.read_relaxation_rows(here / "copy.dat")[1]["final_volume"] == 64.0
    R.write_energies(here / R.ENTHALPIES_FILE, {1: -0.5},
                     "MACE test, e3nn, float32, enthalpy")
    done, _, enthalpies = R.resume_level(
        here, pressed, "configuration.cif", "cif", {1: -1.0, 2: -2.0}
    )
    if sorted(done) != [1] or enthalpies != {1: -0.5}:
        raise SystemExit(f"a missing enthalpy was not noticed: {done}, {enthalpies}")

    # ── -lattice needs the geometry, not just the energy ─────────────────────
    lattice = R.RunOptions(structure="configuration.cif", relax=True,
                           relaxcell=True, lattice="cub")
    write_table(here, [1, 2], variable_cell=True)
    done, results, _ = R.resume_level(
        here, lattice, "configuration.cif", "cif", {1: -1.0, 2: -2.0}
    )
    if sorted(done) != [1, 2]:
        raise SystemExit(f"a relaxed structure on disk was not used for CELL: {done}")
    if results[1].cell is None or abs(results[1].cell[0][0] - 4.0) > 1e-9:
        raise SystemExit(f"the cell was not read back: {results[1].cell}")

    # Without a relaxed structure a variable-cell CELL row cannot be
    # reconstructed, so the configuration is recomputed rather than guessed.
    blind = R.RunOptions(structure="configuration.cif", relax=True,
                         relaxcell=True, lattice="cub", writerelaxed=False)
    done, _, _ = R.resume_level(
        here, blind, "configuration.cif", "cif", {1: -1.0, 2: -2.0}
    )
    if done:
        raise SystemExit(f"a cell was invented for -writerelaxed no: {done}")

    # ── a finished level is not refused for holding its own summaries ───────
    #
    # The up-front check exists to stop a run overwriting results or leaving a
    # summary behind that no longer matches them. Neither can happen on a level
    # this run has nothing to add to, and refusing it anyway made
    #     sod_mace_run.sh -relax -relaxcell -lattice cub
    #     sod_mace_run.sh -relax -relaxcell
    # fail in that order, with every configuration already done.
    with tempfile.TemporaryDirectory() as second:
        finished = level(pathlib.Path(second))
        variable = R.RunOptions(structure="configuration.cif", relax=True,
                                relaxcell=True)
        with_cell = R.RunOptions(structure="configuration.cif", relax=True,
                                 relaxcell=True, lattice="cub")
        write_energies(finished, variable, [1, 2, 3])
        write_table(finished, [1, 2, 3], variable_cell=True)
        for index in (1, 2, 3):
            (finished / f"c{index}" / "relaxed.cif").write_text(CIF)
        (finished / R.CELL_FILE).write_text("4.0 64.0\n4.0 64.0\n4.0 64.0\n")

        if not R.covers_level(finished, {1: -1.0, 2: -2.0, 3: -3.0}):
            raise SystemExit("a level with a row per configuration was called partial")
        if R.covers_level(finished, {1: -1.0, 2: -2.0}):
            raise SystemExit("a level short of a configuration was called finished")

        resumable, clashes = R.plan_resume(
            [finished], "configuration.cif", "cif", variable)
        if clashes:
            raise SystemExit(f"a finished level was refused over {clashes}")
        if sorted(resumable[finished]) != [1, 2, 3]:
            raise SystemExit("the finished level was not offered for resuming")

        # The same files with one configuration missing from ENERGIES: now the
        # run really will rewrite it, and a CELL it does not write would not
        # match what came out, so it is a clash again.
        write_energies(finished, variable, [1, 2])
        _, clashes = R.plan_resume(
            [finished], "configuration.cif", "cif", variable)
        if [path.name for path in clashes] != [R.CELL_FILE]:
            raise SystemExit(
                f"an incomplete level did not flag its stale CELL: {clashes}")

        # And a run that does write CELL is not troubled by one being there.
        _, clashes = R.plan_resume(
            [finished], "configuration.cif", "cif", with_cell)
        if clashes:
            raise SystemExit(f"-lattice was refused over its own CELL: {clashes}")

        # Results from a different calculation are the case the check is for.
        _, clashes = R.plan_resume(
            [finished], "configuration.cif", "cif", SINGLE)
        if not clashes:
            raise SystemExit("a different calculation's results were not protected")

    # ── and -lattice on a finished level writes the CELL it promises ────────
    #
    # "Nothing left to compute" is not "nothing to write": the cells were read
    # back from the relaxed structures in order to decide the level was
    # finished, so writing CELL costs nothing and not writing it left the
    # option silently doing nothing. Only a *missing* summary is written, so an
    # identical rerun still touches no file.
    with tempfile.TemporaryDirectory() as third:
        done_level = level(pathlib.Path(third))
        with_cell = R.RunOptions(structure="configuration.cif", relax=True,
                                 relaxcell=True, lattice="cub")
        write_energies(done_level, with_cell, [1, 2, 3])
        write_table(done_level, [1, 2, 3], variable_cell=True)
        for index in (1, 2, 3):
            (done_level / f"c{index}" / "relaxed.cif").write_text(CIF)

        class StubBackend:
            """Enough of a backend to walk the directories; it computes nothing."""

            DEFAULT_NEIGHBOR_SKIN = 0.0

            @staticmethod
            def read_configurations(config_dirs, structure_name):
                import types
                return [types.SimpleNamespace(index=index, directory=directory)
                        for index, directory in config_dirs], []

        run = R.process_level(
            done_level, "configuration.cif", "cif", None, None, with_cell,
            StubBackend, lambda *_: None, previous={1: -1.0, 2: -2.0, 3: -3.0},
        )
        if run.computed:
            raise SystemExit(f"a finished level recomputed {run.computed}")
        cell_file = done_level / R.CELL_FILE
        if not cell_file.is_file():
            raise SystemExit("-lattice on a finished level wrote no CELL")
        rows = [line.split() for line in cell_file.read_text().splitlines()]
        if len(rows) != 3 or any(len(row) != 2 for row in rows):
            raise SystemExit(f"CELL is not 3 rows of a and V: {rows}")
        if abs(float(rows[0][0]) - 4.0) > 1e-6 or abs(float(rows[0][1]) - 64.0) > 1e-3:
            raise SystemExit(f"the 4 A cube came out as {rows[0]}")

        # An identical rerun leaves the file alone rather than rewriting it.
        stamp = cell_file.stat().st_mtime_ns
        R.process_level(
            done_level, "configuration.cif", "cif", None, None, with_cell,
            StubBackend, lambda *_: None, previous={1: -1.0, 2: -2.0, 3: -3.0},
        )
        if cell_file.stat().st_mtime_ns != stamp:
            raise SystemExit("an identical rerun rewrote CELL")

    # ── results are written as they finish, and a crash resumes from there ──
    #
    # The relaxers report each configuration the moment it leaves the batch, and
    # process_level turns that into files: the relaxed structure immediately,
    # and ENERGIES, the relaxation table and ENTHALPIES on a timer. All three
    # together, because that is what the resume decision needs -- so a run
    # killed part way restarts from its last flush rather than from nothing.
    with tempfile.TemporaryDirectory() as fourth:
        partial = level(pathlib.Path(fourth))
        variable = R.RunOptions(structure="configuration.cif", relax=True,
                                relaxcell=True)

        def result_for(index):
            return R.ResumedResult(
                index=index, initial_energy=-0.5 * index, final_energy=-1.0 * index,
                steps=5, final_fmax=0.01, converged=True,
                cell=[[4.0, 0, 0], [0, 4.0, 0], [0, 0, 4.0]],
                initial_volume=64.0, final_cell_force=0.001, final_pressure=0.01,
            )

        class Backend:
            """A relaxer that reports one configuration and then dies."""

            DEFAULT_NEIGHBOR_SKIN = 0.0
            GPA_PER_EV_A3 = 160.21766208

            def __init__(self, report, then_raise=False):
                self.report = report
                self.then_raise = then_raise
                self.asked = None

            @staticmethod
            def read_configurations(config_dirs, structure_name):
                import types
                return [types.SimpleNamespace(index=index, directory=directory)
                        for index, directory in config_dirs], []

            @staticmethod
            def warm_up(*args, **kwargs):
                return None

            @staticmethod
            def write_relaxed(configuration, result, name, fmt):
                (configuration.directory / name).write_text(CIF)

            def relax(self, todo, model, device, on_done=None, **kwargs):
                self.asked = sorted(item.index for item in todo)
                produced = {index: result_for(index) for index in self.report}
                if on_done is not None:
                    on_done(produced)
                if self.then_raise:
                    raise RuntimeError("killed")
                rest = {item.index: result_for(item.index) for item in todo
                        if item.index not in produced}
                if on_done is not None and rest:
                    on_done(rest)
                return {**produced, **rest}

        # Flush on every completion, so the test does not wait 30 seconds.
        R.FLUSH_SECONDS, saved = 0.0, R.FLUSH_SECONDS
        try:
            dying = Backend(report=[1], then_raise=True)
            try:
                R.process_level(partial, "configuration.cif", "cif", None, None,
                                variable, dying, lambda *_: None)
            except RuntimeError:
                pass
            else:
                raise SystemExit("the stub was supposed to die")

            # What the dead run left behind: configuration 1, complete.
            energies, record = R.read_energies(partial / R.ENERGIES_FILE)
            if sorted(energies) != [1]:
                raise SystemExit(f"a killed run left {sorted(energies)} in ENERGIES")
            if record is None:
                raise SystemExit(
                    "the flushed ENERGIES carries no resume record, so a rerun "
                    "would refuse to continue it")
            if sorted(R.read_relaxation_rows(partial / R.RELAXATION_TABLE)) != [1]:
                raise SystemExit("the relaxation table was not flushed with it")
            if not (partial / "c1" / "relaxed.cif").is_file():
                raise SystemExit("the relaxed structure of a finished "
                                 "configuration was not written")
            for index in (2, 3):
                if (partial / f"c{index}" / "relaxed.cif").is_file():
                    raise SystemExit(f"c{index} was written without being relaxed")

            # And the rerun asks for exactly what is left.
            resumable = R.resumable_energies(partial, variable, "configuration.cif", "cif")
            if sorted(resumable or {}) != [1]:
                raise SystemExit(f"the flushed file was not resumable: {resumable}")
            finishing = Backend(report=[])
            run = R.process_level(partial, "configuration.cif", "cif", None, None,
                                  variable, finishing, lambda *_: None,
                                  previous=resumable)
            if finishing.asked != [2, 3]:
                raise SystemExit(
                    f"the resumed run recomputed {finishing.asked}, not [2, 3]")
            if run.resumed != [1] or run.computed != [2, 3]:
                raise SystemExit(f"resumed {run.resumed}, computed {run.computed}")
            energies, _ = R.read_energies(partial / R.ENERGIES_FILE)
            if sorted(energies) != [1, 2, 3]:
                raise SystemExit(f"the level ended up with {sorted(energies)}")
            if abs(energies[1] + 1.0) > 1e-9:
                raise SystemExit(
                    "the resumed run overwrote the energy it was continuing")
        finally:
            R.FLUSH_SECONDS = saved

    # A flush leaves no temporary file behind, and cannot be seen half written:
    # write_atomic renames into place, so a reader either sees the old file or
    # the new one.
    with tempfile.TemporaryDirectory() as fifth:
        here = pathlib.Path(fifth)
        R.write_energies(here / "ENERGIES", {1: -1.0}, "header", resume={"v": 1})
        if list(here.iterdir()) != [here / "ENERGIES"]:
            raise SystemExit(f"write_atomic left {[p.name for p in here.iterdir()]}")

    print("ok")
