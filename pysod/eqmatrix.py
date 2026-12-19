"""EQMATRIX: the site permutations of the supercell symmetry group.

``combsod`` writes ``EQMATRIX`` alongside ``OPERATORS`` when it enumerates, and
between them they are the symmetry information SOD actually used.  EQMATRIX is
the more useful of the two here because it is already expressed as permutations
of the substitutable sites, which is the form an occupational average wants --
no coordinates, no matrices, no crystallographic library.

The file holds **one block per substitution target**, each block being a
``nop npos`` header line followed by ``nop`` rows of ``npos`` integers.  Row
*op*, column *j* is the site that operator *op* maps site *j* to, numbered
within that target's own sites::

    eqmt(t, att, op) = fulleqmatrix(op, at) - atini_t(t) + 1

so the indices here are 1-based and *local* to the target.  ``ENSEMBLE``, by
contrast, numbers substituted positions globally across the whole supercell atom
list (``global = local + atini_t(t) - 1``, stated in ``src/ensemble_io.f90``),
which is why :func:`offsets` exists.

**Why orbits are all that is needed.**  The occupational average over the full
configurational space is a group average,

    x_j = (1/|G|) sum_S I(S(j) occupied),

and the group acts transitively on each orbit.  By orbit-stabiliser, as *S*
ranges over *G* the image *S(j)* visits every site of *j*'s orbit exactly
``|G|/|O|`` times, so the average collapses to

    x_j = |occupied ∩ O| / |O|

-- a count, not a sum over 192 operators, and exact rather than approximate.
The occupancy is therefore uniform across an orbit, which is also why the output
CIF carries one number per orbit rather than one per site.  :func:`group_average`
performs the honest sum anyway; it exists so the tests can confirm the shortcut
rather than take it on trust.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


class EqmatrixError(ValueError):
    """Raised for an EQMATRIX that does not match the project it belongs to."""


@dataclass
class Block:
    """One target's permutation table."""

    nop: int
    npos: int
    perm: list[list[int]]           # perm[op][j] = image of site j, 0-based

    def orbits(self) -> list[list[int]]:
        """Site orbits under the group, each sorted, in order of first site."""
        seen: set[int] = set()
        found: list[list[int]] = []
        for site in range(self.npos):
            if site in seen:
                continue
            orbit = sorted({self.perm[op][site] for op in range(self.nop)})
            if site not in orbit:
                raise EqmatrixError(
                    f"site {site + 1} is not in its own orbit; the identity "
                    "operator is missing or the table is corrupt"
                )
            found.append(orbit)
            seen.update(orbit)
        return found


def read(path: Path | str) -> list[Block]:
    """Every target block of an EQMATRIX file, in target order."""
    path = Path(path)
    try:
        tokens = path.read_text().split()
    except OSError as exc:
        raise EqmatrixError(f"could not read {path}: {exc}") from exc

    blocks: list[Block] = []
    cursor = 0
    while cursor < len(tokens):
        if cursor + 2 > len(tokens):
            raise EqmatrixError(f"{path}: trailing data after the last block")
        try:
            nop = int(tokens[cursor])
            npos = int(tokens[cursor + 1])
        except ValueError:
            raise EqmatrixError(
                f"{path}: expected a 'nop npos' header for block "
                f"{len(blocks) + 1}, found {tokens[cursor:cursor + 2]}"
            ) from None
        cursor += 2
        needed = nop * npos
        if cursor + needed > len(tokens):
            raise EqmatrixError(
                f"{path}: block {len(blocks) + 1} declares {nop} operators over "
                f"{npos} sites ({needed} entries) but only "
                f"{len(tokens) - cursor} remain"
            )
        perm: list[list[int]] = []
        for op in range(nop):
            row = tokens[cursor:cursor + npos]
            cursor += npos
            try:
                values = [int(value) - 1 for value in row]
            except ValueError:
                raise EqmatrixError(
                    f"{path}: block {len(blocks) + 1}, operator {op + 1}: "
                    "non-integer entry"
                ) from None
            if any(not 0 <= value < npos for value in values):
                raise EqmatrixError(
                    f"{path}: block {len(blocks) + 1}, operator {op + 1} maps a "
                    f"site outside 1..{npos}; combsod writes 0 when an operator "
                    "fails to map an atom onto another atom, which means the "
                    "SGO and the coordinates disagree"
                )
            if len(set(values)) != npos:
                raise EqmatrixError(
                    f"{path}: block {len(blocks) + 1}, operator {op + 1} is not a "
                    "permutation; two sites share an image"
                )
            perm.append(values)
        blocks.append(Block(nop=nop, npos=npos, perm=perm))
    if not blocks:
        raise EqmatrixError(f"{path}: no blocks; did combsod write it?")
    return blocks


def offsets(natsp: list[int], sptarget: list[int]) -> list[int]:
    """``atini_t`` for each target: the global index its site 1 carries.

    Transcribed from ``build_symmetry`` in ``src/combsod.f90``::

        atini_t(t) = 1 + sum(natsp(sp) for sp < sptarget(t))

    Note that the offset counts *every* species before the target, not only the
    other targets, so it cannot be inferred from the target site counts alone.
    """
    out = []
    for species in sptarget:
        out.append(1 + sum(natsp[:species - 1]))
    return out


def orbit_occupancy(orbits: list[list[int]], occupied: set[int]) -> list[float]:
    """Orbit-averaged occupancy of one configuration, one orbit at a time.

    This is the collapsed group average described in the module docstring: the
    fraction of each orbit's sites that the configuration occupies.
    """
    return [len(occupied & set(orbit)) / len(orbit) for orbit in orbits]


def group_average(block: Block, occupied: set[int]) -> list[float]:
    """The same quantity by explicit summation over every group operation.

    ``(1/|G|) sum_S I(S(j) occupied)`` for every site *j*.  Slower than
    :func:`orbit_occupancy` by a factor of ``|G|`` and used only to verify it.
    """
    out = []
    for site in range(block.npos):
        hits = sum(1 for op in range(block.nop) if block.perm[op][site] in occupied)
        out.append(hits / block.nop)
    return out
