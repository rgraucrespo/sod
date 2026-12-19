"""Reading a CIF, with the disorder left in it.

SOD's input is a *parent* structure plus a statement of what is disordered on
which site, so the CIF fields that matter here are exactly the ones a
structure-reading library normally throws away.  ``ase.io.read`` resolves a CIF
to a definite set of atoms: partial occupancies are dropped or collapsed, and
the symmetry is expanded into P1.  Both are the opposite of what ``cif2sod``
needs -- the partial occupancies *are* the composition it has to reproduce, and
the symmetry operators *are* the SGO file it has to write.

So this is a small reader of its own rather than a call into ase, and it stays
inside the standard library for the same reason ``atomdata2peaks`` does: turning
a CIF into an INSOD is text in, text out, and asking a user to install torch
before they can set up a project would be absurd.

What it understands is the subset of CIF 1.1 that real structure files use:
data blocks, tag/value pairs, ``loop_`` tables, single- and double-quoted
strings, semicolon text fields, ``#`` comments, and numbers carrying a standard
uncertainty (``0.3055(3)``).  What it does not understand -- save frames, ``stop_``,
CIF 2.0 lists and tables -- does not appear in the files this tool is pointed at,
and raises rather than being silently misread.

Tag names are matched case-insensitively (CIF says they are), which is what lets
the reader accept both the current ``_space_group_symop_operation_xyz`` and the
deprecated ``_symmetry_equiv_pos_as_xyz`` that most files in circulation still
carry.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path


class CifError(ValueError):
    """Raised for a CIF this reader cannot make sense of."""


# Tag spellings for the same quantity, current name first.  A CIF written any
# time in the last thirty years uses one of these; which one is not the user's
# problem.
CELL_LENGTH_TAGS = ("_cell_length_a", "_cell_length_b", "_cell_length_c")
CELL_ANGLE_TAGS = ("_cell_angle_alpha", "_cell_angle_beta", "_cell_angle_gamma")
SYMOP_TAGS = ("_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz")
SPACEGROUP_NUMBER_TAGS = ("_space_group_it_number", "_symmetry_int_tables_number")
SPACEGROUP_NAME_TAGS = (
    "_space_group_name_h-m_alt",
    "_symmetry_space_group_name_h-m",
    "_space_group_name_hall",
)


@dataclass
class CifBlock:
    """One ``data_`` block: its scalar items and its loops."""

    name: str
    items: dict[str, str] = field(default_factory=dict)
    loops: list[tuple[list[str], list[list[str]]]] = field(default_factory=list)

    def get(self, *tags: str) -> str | None:
        """The first of *tags* the block carries, or None."""
        for tag in tags:
            value = self.items.get(tag.lower())
            if value is not None and value not in (".", "?"):
                return value
        return None

    def loop_with(self, *tags: str) -> tuple[list[str], list[list[str]]] | None:
        """The first loop containing any of *tags*."""
        wanted = {tag.lower() for tag in tags}
        for tags_in_loop, rows in self.loops:
            if wanted & set(tags_in_loop):
                return tags_in_loop, rows
        return None

    def column(self, tags_in_loop: list[str], rows: list[list[str]], *tags: str):
        """One column of a loop, by any of its accepted tag spellings."""
        for tag in tags:
            key = tag.lower()
            if key in tags_in_loop:
                index = tags_in_loop.index(key)
                return [row[index] for row in rows]
        return None


def _split_line(line: str) -> list[tuple[str, str]]:
    """Tokenise one line into (kind, text), honouring quotes and ``#`` comments.

    A quote only closes a CIF string when whitespace or end-of-line follows it,
    which is what lets a legitimate apostrophe survive inside a value.
    """
    tokens: list[tuple[str, str]] = []
    i, n = 0, len(line)
    while i < n:
        char = line[i]
        if char in " \t":
            i += 1
            continue
        if char == "#":
            break
        if char in "'\"":
            i += 1
            start = i
            while i < n and not (line[i] == char and (i + 1 >= n or line[i + 1] in " \t")):
                i += 1
            if i >= n:
                raise CifError(f"unterminated quoted string: {line.strip()}")
            tokens.append(("value", line[start:i]))
            i += 1
            continue
        start = i
        while i < n and line[i] not in " \t":
            i += 1
        word = line[start:i]
        lowered = word.lower()
        if lowered.startswith("data_"):
            tokens.append(("data", word[5:]))
        elif lowered == "loop_":
            tokens.append(("loop", ""))
        elif lowered in ("save_", "global_", "stop_") or lowered.startswith("save_"):
            raise CifError(
                f"this CIF uses '{word}', which this reader does not support. "
                "Export a plain structure CIF (one data block, no save frames)."
            )
        elif word.startswith("_"):
            tokens.append(("tag", lowered))
        else:
            tokens.append(("value", word))
    return tokens


def _tokenise(text: str) -> list[tuple[str, str]]:
    tokens: list[tuple[str, str]] = []
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith(";"):
            # A semicolon text field: everything up to the next line that starts
            # with a semicolon is one value, comments and quotes included.
            body = [line[1:]]
            i += 1
            while i < len(lines) and not lines[i].startswith(";"):
                body.append(lines[i])
                i += 1
            if i >= len(lines):
                raise CifError("unterminated semicolon text field")
            i += 1
            tokens.append(("value", "\n".join(body).strip()))
            continue
        tokens.extend(_split_line(line))
        i += 1
    return tokens


def parse(text: str) -> list[CifBlock]:
    """Every data block in *text*, in file order."""
    tokens = _tokenise(text)
    blocks: list[CifBlock] = []
    current: CifBlock | None = None
    i = 0
    while i < len(tokens):
        kind, value = tokens[i]
        if kind == "data":
            current = CifBlock(name=value)
            blocks.append(current)
            i += 1
        elif current is None:
            raise CifError(f"content before the first data_ block: {value!r}")
        elif kind == "loop":
            i += 1
            loop_tags: list[str] = []
            while i < len(tokens) and tokens[i][0] == "tag":
                loop_tags.append(tokens[i][1])
                i += 1
            if not loop_tags:
                raise CifError("loop_ with no tags")
            values: list[str] = []
            while i < len(tokens) and tokens[i][0] == "value":
                values.append(tokens[i][1])
                i += 1
            if not values or len(values) % len(loop_tags) != 0:
                raise CifError(
                    f"loop over {loop_tags[0]} has {len(values)} values, which is "
                    f"not a whole number of rows of {len(loop_tags)} columns"
                )
            width = len(loop_tags)
            rows = [values[j:j + width] for j in range(0, len(values), width)]
            current.loops.append((loop_tags, rows))
        elif kind == "tag":
            if i + 1 >= len(tokens) or tokens[i + 1][0] != "value":
                raise CifError(f"{value} has no value")
            current.items[value] = tokens[i + 1][1]
            i += 2
        else:
            raise CifError(f"unexpected value outside a loop or tag: {value!r}")
    if not blocks:
        raise CifError("no data_ block found; is this a CIF?")
    return blocks


def read(path: Path | str, block: str | None = None) -> CifBlock:
    """The named data block of a CIF file, or the first one."""
    path = Path(path)
    try:
        text = path.read_text(errors="replace")
    except OSError as exc:
        raise CifError(f"could not read {path}: {exc}") from exc
    blocks = parse(text)
    if block is None:
        return blocks[0]
    for candidate in blocks:
        if candidate.name == block:
            return candidate
    names = ", ".join(repr(candidate.name) for candidate in blocks)
    raise CifError(f"no data block named {block!r} in {path}; it has {names}")


_ESD = re.compile(r"\(\s*[0-9]+\s*\)\s*$")


def number(token: str, what: str) -> float:
    """A CIF numeric value, with any standard uncertainty dropped."""
    cleaned = _ESD.sub("", str(token).strip())
    try:
        return float(cleaned)
    except ValueError:
        raise CifError(f"could not read {what} as a number: {token!r}") from None


def decimals(token: str) -> int:
    """How many decimal places the file actually wrote.

    This is what bounds the precision of an occupancy: ``0.333`` is a three-digit
    rendering of something, and treating it as exactly 333/1000 would reject a
    supercell that reproduces 1/3 perfectly well.  Callers turn this into a
    tolerance rather than guessing one.
    """
    cleaned = _ESD.sub("", str(token).strip())
    if "e" in cleaned.lower():
        return 12
    _, _, fraction = cleaned.partition(".")
    return len(fraction)
