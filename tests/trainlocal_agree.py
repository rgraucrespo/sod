"""A standalone prediction run must reproduce the training run exactly."""
import csv
import pathlib
import sys

root = pathlib.Path(sys.argv[1])


def load(name):
    with open(root / name) as handle:
        return {
            (row["configuration"], row["atom_index"]): float(row["prediction"])
            for row in csv.DictReader(handle)
        }


trained = load("runs/a/predictions.csv")
predicted = load("runs/p/predictions.csv")
assert trained.keys() == predicted.keys(), (len(trained), len(predicted))
worst = max(abs(trained[key] - predicted[key]) for key in trained)
assert worst == 0.0, f"predict disagrees with train by {worst}"

print("ok")
