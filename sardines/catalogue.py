"""Canonical SCA1 encodings. Permutations act on ports, never on counts."""

import csv
from functools import lru_cache
from itertools import permutations, product
from math import factorial

NAMES = ("N", "NE", "E", "SE", "S", "SW", "W", "NW")
MOORE = ((-1, 0), (-1, 1), (0, 1), (1, 1), (1, 0), (1, -1), (0, -1), (-1, -1))
HEX = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))
AXES = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, 0, 0), (0, -1, 0), (0, 0, -1))
EDGES = tuple(v for v in product((-1, 0, 1), repeat=3) if sum(map(abs, v)) == 2)
CORNERS = tuple(product((-1, 1), repeat=3))
# Short names are unique within this release.
FAMILIES = {
    "LN2": ("1;LN;E1;E1;B;C2", 2),
    "LN4": ("1;LN;E2;E2;B;C2", 4),
    "LN2F": ("1;LN;E1;E1;F;C2", 2),
    "SQ4": ("2;SQ;E1;E1;B;D4", 4),
    "SQ8": ("2;SQ;M1;M1;B;D4", 8),
    "TR3P": ("2;TR;E1;E1;BP;D6", 3),
    "TR3I": ("2;TR;E1;E1;BI;D6", 3),
    "HX6": ("2;HX;E1;E1;B;D6", 6),
    "CU6": ("3;CU;E1;E1;B;Oh", 6),
    "CU18": ("3;CU;C18;C18;B;Oh", 18),
    "CU26": ("3;CU;M1;M1;B;Oh", 26),
}
SMALL = tuple(f for f, (_, n) in FAMILIES.items() if n <= 8)


@lru_cache(None)
def actions(family):
    """Port permutations as pullbacks. For triangles also act on cell type."""
    _, n = FAMILIES[family]
    identity = tuple(range(n))
    if family.startswith("LN"):
        return (identity, identity[::-1])
    if family.startswith("TR"):
        return tuple(
            tuple(i + 3 * t for t in order for i in p)
            for order in ((0, 1), (1, 0))
            for p in permutations(range(3))
        )
    if family.startswith("CU"):
        ports = (AXES + EDGES + CORNERS)[:n]
        return tuple(
            tuple(ports.index(tuple(s[i] * v[p[i]] for i in range(3))) for v in ports)
            for p in permutations(range(3))
            for s in product((-1, 1), repeat=3)
        )
    return tuple(
        tuple((k + sign * i) % n for i in range(n))
        for k in range(0, n, 2 if family == "SQ8" else 1)
        for sign in (1, -1)
    )


def orbit(family, word):
    word = tuple(word)
    _, n = FAMILIES[family]
    if family == "LN2F":
        if len(word) != 2 or set(word) - {1, 2}:
            raise ValueError("Use two destination indices in {1,2}.")
        return {word, tuple(3 - i for i in word)}
    expected = tuple(range(1, n + 1))
    if family.startswith("TR"):
        if len(word) != 6 or any(
            tuple(sorted(part)) != expected for part in (word[:3], word[3:])
        ):
            raise ValueError("Concatenate two permutations of 1,2,3.")
        if family == "TR3P" and word[:3] != word[3:]:
            raise ValueError("The two coupled port words must agree.")
    elif tuple(sorted(word)) != expected:
        raise ValueError(f"Use a permutation of 1 through {n}.")
    return {tuple(word[i] for i in p) for p in actions(family)}


def class_count(family):
    if family in ("TR3P", "TR3I", "LN2F"):
        return len(representatives(family))
    return factorial(FAMILIES[family][1]) // len(actions(family))


@lru_cache(None)
def representatives(family):
    """Sorted inverse words, except for LN2F which uses forward port indices."""
    if family not in SMALL:
        raise ValueError("CU18 and CU26 support counting and canonicalization only.")
    n = FAMILIES[family][1]
    words = permutations(range(1, n + 1))
    if family == "LN2F":
        words = product((1, 2), repeat=2)
    elif family.startswith("TR"):
        ports = list(words)
        words = (a + b for a in ports for b in ports if family == "TR3I" or a == b)
    if family == "SQ8":
        return tuple(w for w in words if w[0] == min(w[::2]) and w[1] < w[-1])
    return tuple(sorted({min(orbit(family, w)) for w in words}))


def representative(family, rank):
    rows = representatives(family)
    if not 1 <= rank <= len(rows):
        raise ValueError(f"Rank must be between 1 and {len(rows)}.")
    return rows[rank - 1]


def identify(family, word):
    return representatives(family).index(min(orbit(family, word))) + 1


def identifier(family, rank):
    if not 1 <= rank <= class_count(family):
        raise ValueError("Class index outside family.")
    return f"SCA1[{FAMILIES[family][0]};{rank}]"


def forward(word):
    """Convert a single inverse word to zero-based destination ports."""
    word = tuple(word)
    return tuple(word.index(k) for k in range(1, len(word) + 1))


def export(directory):
    directory.mkdir(exist_ok=True, parents=True)
    for name, families in [
        ("sq8", ("SQ8",)),
        ("small", tuple(f for f in SMALL if f != "SQ8")),
    ]:
        with (directory / (name + ".csv")).open(
            "w", encoding="utf-8", newline=""
        ) as file:
            out = csv.writer(file, lineterminator="\n")
            out.writerow(
                ["family", "rank", "rule_id", "word", "orbit_size"]
                + (["phi_" + str(k) for k in range(1, 9)] if name == "sq8" else [])
            )
            for family in families:
                for j, w in enumerate(representatives(family), 1):
                    row = [
                        family,
                        j,
                        identifier(family, j),
                        "".join(map(str, w)),
                        len(orbit(family, w)),
                    ]
                    if family == "SQ8":
                        row.extend(NAMES[i] for i in forward(w))
                    out.writerow(row)
