"""ATOMDATA parsing: sparse, unordered, and never silently repaired.

A label names an atom by its 1-based position in the structure's atom order.
Every rejection here is a case where accepting the file would attach a real
number to the wrong atom, or invent one that was never calculated.
"""
import sys

sys.path.insert(0, sys.argv[1])
import pysod.structures as D  # noqa: E402

# Free row order, comments (whole-line and trailing), blank lines, a genuine
# zero, and Fortran D exponents -- which is what a SOD user's own scripts emit.
text = """# atom_index property_value
19  -649.05

7   0.0            # a real zero is a label, not a missing value
1   2.86e2
3   1.234D+02
"""
got = D.parse_atomdata(text, 64, source="n04/c01/ATOMDATA")
assert got == {1: 286.0, 3: 123.4, 7: 0.0, 19: -649.05}, got
assert list(got) == sorted(got), "labels must come back in atom order"

# An empty or comment-only file has no labels. It does not have zeros.
assert D.parse_atomdata("# nothing here\n\n", 64, source="x") == {}

rejected = {
    "three fields": "1 2 3\n",
    "one field": "1\n",
    "non-integer index": "1.5  2.0\n",
    "index 0": "0  2.0\n",
    "index past natoms": "65  2.0\n",
    "duplicate index": "1 2.0\n1 3.0\n",
    "NaN": "1  nan\n",
    "infinity": "1  -inf\n",
}
for what, bad in rejected.items():
    try:
        D.parse_atomdata(bad, 64, source="n04/c01/ATOMDATA")
    except D.TrainLocalError as exc:
        message = str(exc)
        # The user is looking at hundreds of configuration directories, so the
        # message has to say which file and which line.
        assert "n04/c01/ATOMDATA" in message, (what, message)
        assert "line " in message, (what, message)
    else:
        raise SystemExit(f"accepted {what}")

# natoms=None is for a caller with no structure in hand -- atomdata2peaks, which
# reads a file this package wrote. It drops the upper bound and nothing else.
assert D.parse_atomdata("900  1.0\n", None, source="x") == {900: 1.0}
for what, bad in rejected.items():
    if what == "index past natoms":
        continue
    try:
        D.parse_atomdata(bad, None, source="n04/c01/ATOMDATA")
    except D.TrainLocalError:
        pass
    else:
        raise SystemExit(f"accepted {what} with natoms=None")

print("ok")
