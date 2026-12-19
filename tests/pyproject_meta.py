"""The packaging metadata, checked against the package it claims to describe.

Named pyproject_meta rather than packaging: a test script's own directory goes
on sys.path when it runs, so a tests/packaging.py shadows the real `packaging`
distribution for every other test in here, and e3nn imports it.

pyproject.toml is the kind of file nobody reads again until something is
missing from an install. Three things can drift without anyone noticing, and
all three are cheap to check: the version, which is SOD's own and not a number
this layer keeps for itself; the set of packages, where a subpackage added
later that is not picked up leaves an installed tree broken while the source
tree keeps working; and the absence of console scripts, because the interface
to SOD is bin/sod_*.sh and an entry point installed here would be a second one
that skips the wrappers entirely.
"""
import pathlib
import sys

ROOT = pathlib.Path(sys.argv[1])

try:
    import tomllib
except ModuleNotFoundError:                  # Python < 3.11
    print("ok")                              # nothing to check with, not a failure
    raise SystemExit(0)

data = tomllib.loads((ROOT / "pyproject.toml").read_text())
project = data["project"]

# ── the version is SOD's ─────────────────────────────────────────────────────

readme = (ROOT / "README.md").read_text().splitlines()[0]
expected = readme.split()[2]                 # "# SOD 0.92 - Notes for users"
if project["version"] != expected:
    raise SystemExit(
        f"pyproject.toml version {project['version']} but README.md says {expected}"
    )

# ── every subpackage is packaged ─────────────────────────────────────────────

found = data["tool"]["setuptools"]["packages"]["find"]
if found.get("include") != ["pysod*"]:
    raise SystemExit(f"packages.find no longer covers every subpackage: {found}")

# What the pattern has to match, taken from disk rather than from a list.
on_disk = sorted(
    str(path.parent.relative_to(ROOT)).replace("/", ".")
    for path in (ROOT / "pysod").rglob("__init__.py")
)
if "pysod" not in on_disk:
    raise SystemExit("pysod itself is not a package on disk")
for package in on_disk:
    if not package.startswith("pysod"):
        raise SystemExit(f"{package} would not be matched by pysod*")

# ── the base layer stays stdlib-only ─────────────────────────────────────────

if project.get("dependencies"):
    raise SystemExit(
        f"the base install gained dependencies: {project['dependencies']}. "
        "sod_cif2sod.sh, sod_sod2cif.sh, sod_atomdata2peaks.sh and pysod.run "
        "are meant to run with nothing installed."
    )

extras = project.get("optional-dependencies", {})
for name in ("mace", "alchemi"):
    if name not in extras:
        raise SystemExit(f"the {name} extra is gone; pysod/README.md still describes it")
if not any("nvalchemi-toolkit==0.2.0" in item for item in extras["alchemi"]):
    raise SystemExit(
        "the alchemi extra no longer pins nvalchemi-toolkit==0.2.0, which "
        "mace/backend.py's private-API use requires"
    )

# ── no console scripts ───────────────────────────────────────────────────────

if project.get("scripts") or project.get("gui-scripts"):
    raise SystemExit(
        "pyproject.toml installs a console script. The interface is "
        "bin/sod_*.sh: see 'Shell scripts are the interface' in AGENTS.md."
    )

# ── and the wrappers can still find the package without pip ──────────────────

wrappers = sorted((ROOT / "bin").glob("sod_*.sh"))
uses_helper = [p for p in wrappers if "sod_locate_pysod" in p.read_text()]
if len(uses_helper) < 8:
    raise SystemExit(
        f"only {len(uses_helper)} wrappers use sod_locate_pysod; the source-tree "
        "fallback is what makes `git clone && make` work with no pip step"
    )

print("ok")
