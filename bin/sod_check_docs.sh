#!/usr/bin/env bash
# sod_check_docs.sh — documentation consistency checks
#
# Usage: ./bin/sod_check_docs.sh
#
# README.md is the offline manual; docs/ is the same material restructured for
# readthedocs.  Both are edited by hand, so they drift.  This script checks the
# handful of facts that actually go stale when one copy is updated and the
# other is not.  Exit status is 0 if all checks pass, 1 otherwise.
#
#   version      the release string agrees across README.md, docs/conf.py,
#                VERSIONS.md, pyproject.toml and every src/*.f90 banner
#   examples     every examples/exampleNN/ directory is named in README.md
#                (docs/examples.rst is a curated selection, not a catalogue,
#                so it is deliberately not checked)
#   scripts      every user-facing bin/sod_*.sh is named in README.md and
#                somewhere under docs/
#   notebooks    every tracked *.ipynb is named in README.md, carries no
#                outputs, and has the cell ids nbformat 4.5 requires
#   readme-toc   every in-page link in README.md resolves to a heading
#   sphinx       docs/ builds with warnings as errors (SKIP without sphinx)
#
# In the development repository, AGENTS.md carries the section-to-page map
# between README.md and docs/.

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT" || exit 1

pass=0; fail=0; skip=0
label_fmt="%-14s"
pass_line() { printf "PASS  $label_fmt  %s\n" "$1" "$2"; pass=$((pass+1)); }
fail_line() { printf "FAIL  $label_fmt  %s\n" "$1" "$2"; fail=$((fail+1)); }
skip_line() { printf "SKIP  $label_fmt  %s\n" "$1" "$2"; skip=$((skip+1)); }
detail()    { sed 's/^/          /'; }

# ── version ──────────────────────────────────────────────────────────────────

readme_v=$(sed -n '1s/^# SOD \([0-9][0-9.]*\).*/\1/p' README.md)
conf_v=$(sed -n 's/^release = "\([0-9][0-9.]*\)"/\1/p' docs/conf.py)
versions_v=$(sed -n 's/^## Version \([0-9][0-9.]*\).*/\1/p' VERSIONS.md | head -1)
banner_v=$(grep -ho "version [0-9][0-9]*\.[0-9][0-9]*" src/*.f90 | awk '{print $2}' | sort -u)
# pysod is part of SOD rather than a separate project, so its packaging version
# is the same number and drifts the moment somebody forgets it.
pyproject_v=$(sed -n 's/^version = "\([0-9][0-9.]*\)"/\1/p' pyproject.toml)

if [ -z "$readme_v" ] || [ -z "$conf_v" ] || [ -z "$versions_v" ] || [ -z "$pyproject_v" ]; then
    fail_line version "could not read a version from README.md, docs/conf.py, VERSIONS.md or pyproject.toml"
elif [ "$readme_v" != "$conf_v" ] || [ "$readme_v" != "$versions_v" ] || [ "$readme_v" != "$pyproject_v" ]; then
    fail_line version "README.md=$readme_v docs/conf.py=$conf_v VERSIONS.md=$versions_v pyproject.toml=$pyproject_v"
elif [ "$(printf '%s\n' "$banner_v" | wc -l)" -ne 1 ] || [ "$banner_v" != "$readme_v" ]; then
    fail_line version "src/*.f90 startup banners disagree with $readme_v"
    printf '%s\n' "$banner_v" | detail
else
    pass_line version "$readme_v everywhere"
fi

# ── examples ─────────────────────────────────────────────────────────────────

# Two catalogues, both of which have to name every example: README.md is the
# manual, and examples/README is what a user reads standing in that directory.
# Only the first was checked, and examples/README drifted a month behind --
# missing two examples, and still carrying two configuration counts that had
# been corrected in README.md.
missing=""
missing_ex=""
for d in examples/example[0-9][0-9]; do
    [ -d "$d" ] || continue
    name=$(basename "$d")
    grep -q "$name" README.md || missing="$missing $name"
    grep -q "$name" examples/README || missing_ex="$missing_ex $name"
done
if [ -n "$missing" ] || [ -n "$missing_ex" ]; then
    [ -n "$missing" ]    && fail_line examples "not described in README.md:$missing"
    [ -n "$missing_ex" ] && fail_line examples "not described in examples/README:$missing_ex"
else
    pass_line examples "all $(ls -d examples/example[0-9][0-9] | wc -l | tr -d ' ') in README.md and examples/README"
fi

# ── scripts ──────────────────────────────────────────────────────────────────

# sod_common.sh is sourced, not called; the two maintenance scripts are not
# part of the documented workflow.
skip_scripts="sod_common.sh sod_run_tests.sh sod_check_docs.sh"
miss_readme=""; miss_docs=""
for f in bin/sod_*.sh; do
    s=$(basename "$f")
    case " $skip_scripts " in *" $s "*) continue ;; esac
    grep -q "$s" README.md            || miss_readme="$miss_readme $s"
    grep -rq "$s" docs/*.rst          || miss_docs="$miss_docs $s"
done
if [ -n "$miss_readme" ] || [ -n "$miss_docs" ]; then
    [ -n "$miss_readme" ] && fail_line scripts "missing from README.md:$miss_readme"
    [ -n "$miss_docs" ]   && fail_line scripts "missing from docs/:$miss_docs"
else
    pass_line scripts "every wrapper documented in both"
fi

# ── notebooks ────────────────────────────────────────────────────────────────

# Notebooks ship with the example they live in, so they are documentation like
# README.md and docs/, and are checked like them. Two rules, both of which are
# easier to enforce than to remember: every shipped notebook is named in the
# README, and none carries its outputs. A notebook committed with outputs is
# large, diffs unreadably, and pretends to a reader that the numbers in it came
# from their own tree.
nb_out=$(git ls-files '*.ipynb' | python3 -c '
import json, pathlib, sys

unlisted, with_output, unreadable, no_ids = [], [], [], []
readme = pathlib.Path("README.md").read_text()
for line in sys.stdin.read().split():
    path = pathlib.Path(line)
    if path.name not in readme and str(path) not in readme:
        unlisted.append(str(path))
    try:
        document = json.loads(path.read_text())
    except Exception as exc:
        unreadable.append(f"{path}: {exc}")
        continue
    cells = document.get("cells", [])
    for cell in cells:
        if cell.get("outputs") or cell.get("execution_count") is not None:
            with_output.append(str(path))
            break
    # nbformat 4.5 requires a cell id, and a future version makes its absence a
    # hard error. nbconvert only warns, so a notebook written by hand passes
    # every check here and then nags whoever runs it.
    if document.get("nbformat_minor", 0) >= 5:
        if any("id" not in cell for cell in cells):
            no_ids.append(str(path))
if unlisted:
    print("not described in README.md: " + ", ".join(sorted(unlisted)))
if with_output:
    print("committed with outputs: " + ", ".join(sorted(set(with_output))))
if no_ids:
    print("cells without an id field (nbformat 4.5+): " + ", ".join(sorted(set(no_ids))))
for line in unreadable:
    print("unreadable: " + line)
')
nb_count=$(git ls-files '*.ipynb' | wc -l | tr -d ' ')
if [ -n "$nb_out" ]; then
    # A here-string, not a pipe: fail_line keeps the count, and a loop on the
    # right of a pipe runs in a subshell where that count goes nowhere.
    while IFS= read -r line; do
        [ -n "$line" ] && fail_line notebooks "$line"
    done <<< "$nb_out"
elif [ "$nb_count" -eq 0 ]; then
    pass_line notebooks "none tracked yet"
else
    pass_line notebooks "$nb_count named in README.md, none carrying outputs"
fi

# ── readme-toc ───────────────────────────────────────────────────────────────

toc_out=$(python3 - <<'PY'
import io, re, sys

text = io.open("README.md", encoding="utf-8").read()

def is_fence(line):
    s = line.strip()
    # a fence info string may not contain backticks, so ```cmd``` is inline code
    return s.startswith("```") and "`" not in s[3:]

def slug(title):
    s = re.sub(r"[^\w\s-]", "", title.lower(), flags=re.UNICODE)
    return s.replace(" ", "-")

fence = False
counts = {}
for line in text.split("\n"):
    if is_fence(line):
        fence = not fence
        continue
    if fence or not re.match(r"^#{1,6} ", line):
        continue
    a = slug(line.lstrip("#").strip())
    counts[a] = counts.get(a, 0) + 1

valid = set()
for a, n in counts.items():
    valid.add(a)
    valid.update(f"{a}-{i}" for i in range(1, n))

broken = sorted({m.group(1) for m in re.finditer(r"\]\(#([^)]+)\)", text)
                 if m.group(1) not in valid})
dups = sorted(a for a, n in counts.items() if n > 1)
links = len(re.findall(r"\]\(#", text))

if broken:
    print("BROKEN " + " ".join(broken))
elif dups:
    print("DUPS " + " ".join(dups))
else:
    print(f"OK {links}")
PY
) || toc_out="ERROR"
case "$toc_out" in
    OK*)     pass_line readme-toc "${toc_out#OK } in-page links resolve" ;;
    BROKEN*) fail_line readme-toc "unresolved anchors: ${toc_out#BROKEN }" ;;
    DUPS*)   fail_line readme-toc "duplicate heading slugs: ${toc_out#DUPS }" ;;
    *)       fail_line readme-toc "anchor check could not run" ;;
esac

# ── sphinx ───────────────────────────────────────────────────────────────────

sphinx=""
if command -v sphinx-build >/dev/null 2>&1; then
    sphinx="sphinx-build"
elif python3 -c "import sphinx" >/dev/null 2>&1; then
    sphinx="python3 -m sphinx"
fi
if [ -z "$sphinx" ]; then
    skip_line sphinx "sphinx-build not found (pip install -r docs/requirements.txt)"
else
    tmp=$(mktemp -d)
    if out=$($sphinx -b html -W --keep-going -q docs "$tmp" 2>&1); then
        pass_line sphinx "docs build clean with -W"
    else
        fail_line sphinx "docs build has warnings or errors"
        printf '%s\n' "$out" | head -20 | detail
    fi
    rm -rf "$tmp"
fi

# ── summary ──────────────────────────────────────────────────────────────────

echo
echo "passed: $pass   failed: $fail   skipped: $skip"
[ "$fail" -eq 0 ]
