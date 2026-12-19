"""Command line for native cluster expansion discovery and fitting."""

import argparse
from importlib.util import find_spec
from pathlib import Path

from ..cefit import crossval, scan, train
from ..cefit.features import evaluate_features
from ..run import SodRunError
from ..paths import SodLayoutError, find_level_name, find_project_root
from ..settings import load


def main():
    parser = argparse.ArgumentParser(description="Inspect, cross-validate and fit a binary cluster expansion")
    parser.add_argument("command", choices=["scan", "crossval", "train"])
    parser.add_argument("-configs", type=Path, help="restrict to a CONFSELECT configuration list")
    parser.add_argument("-ince", type=Path, help="report the basis from this INCE file")
    parser.add_argument("-folds", type=int, help="number of cross-validation folds")
    parser.add_argument("-seed", type=int, help="cross-validation seed")
    parser.add_argument("-offsets", choices=["absolute", "per-level"])
    parser.add_argument("-weights", choices=["uniform", "uncertainty"])
    parser.add_argument("-rcond", type=float, help="relative singular-value threshold")
    parser.add_argument("-force", action="store_true", help="replace existing outputs after validation")
    args = parser.parse_args()
    try:
        cwd = Path.cwd()
        root = find_project_root(cwd)
        level = find_level_name(root, cwd)
        scope = root / level if level else root
        settings = scope / "cefit_settings.yaml"
        if not settings.is_file():
            settings = root / settings.name
        configs = args.configs
        defaults = {}
        if settings.is_file():
            schema = {"data": {"configs": ("configs", str)},
                      "fit": {"offsets": ("offsets", str), "weights": ("weights", str),
                              "rcond": ("rcond", float)},
                      "validation": {"folds": ("folds", int), "seed": ("seed", int)}}
            choices = {"offsets": ["absolute", "per-level"], "weights": ["uniform", "uncertainty"]}
            defaults = load(settings, schema, choices, parser)
            if configs is None and "configs" in defaults:
                configs = settings.parent / defaults["configs"]
        basis = args.ince or (scope / "INCE" if (scope / "INCE").is_file() else root / "INCE")
        if args.command != "crossval" and (args.folds is not None or args.seed is not None):
            parser.error("-folds and -seed apply to crossval")
        if args.command != "scan":
            if find_spec("numpy") is None:
                parser.error('NumPy is required for fitting. Install SOD with the optional [ce] extra.')
            options = {"ince": basis, "configs": configs, "force": args.force}
            for name, fallback in (("offsets", "absolute"), ("weights", "uniform"), ("rcond", None)):
                value = getattr(args, name)
                options[name] = defaults.get(name, fallback) if value is None else value
            command = train
            if args.command == "crossval":
                command = crossval
                options["folds"] = defaults.get("folds", 5) if args.folds is None else args.folds
                options["seed"] = defaults.get("seed", 0) if args.seed is None else args.seed
            run = command(root, level, **options)
            print(("Reused: " if run.reused else "Wrote: ") + str(run.report))
            if run.model is not None:
                print(f"CE model: {run.model}")
            return
        result = scan(root, level, configs=configs)
        catalogue = None
        if args.ince is not None or basis.is_file():
            catalogue = evaluate_features(root, result, basis, catalogue_only=True)
    except (OSError, ValueError, SodLayoutError, SodRunError) as exc:
        parser.error(str(exc))

    print(f"Binary target: {result.parent} -> {result.substituent}, "
          f"{result.n_sites} sites in {result.n_cells} parent cells")
    print(f"{len(result.observations)} selected configuration(s), energies in total eV")
    for item in result.coverage:
        if item.enumerated is None:
            print(f"  {item.level}: no ENSEMBLE or energy data")
        else:
            print(f"  {item.level}: {item.labelled}/{item.enumerated} labelled, "
                  f"{item.selected} selected, {item.without_energy} without energy")
    if catalogue is not None:
        print("CE basis (multiplicity per parent cell)")
        for orbit in catalogue.orbits:
            print(f"  {orbit.id}  order {orbit.order}  multiplicity {orbit.multiplicity}"
                  f"  diameter {orbit.diameter:.6g} Å")
    if result.missing_requested:
        print("Requested configurations without usable labels: "
              + ", ".join(result.missing_requested))


if __name__ == "__main__":
    main()
