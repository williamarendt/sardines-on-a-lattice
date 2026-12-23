"""Direct finite-box implementation of the catalogued small families."""

import numpy as np

from .catalogue import AXES, HEX, MOORE, forward, representative

PORTS = {
    "SQ8": MOORE,
    "SQ4": MOORE[::2],
    "LN2": ((-1,), (1,)),
    "LN2F": ((-1,), (1,)),
    "LN4": ((-2,), (-1,), (1,), (2,)),
    "CU6": AXES,
    "HX6": HEX,
}
# A(i,j) -> B(i,j), B(i-1,j), B(i,j-1). Reverse all three on B.
TRIANGLE = ((0, 0, 1), (-1, 0, 1), (0, -1, 1))


def step(state, family="SQ8", rank=3240, boundary="P"):
    """Return a Boolean array. P counts ports with multiplicity on small boxes."""
    word = representative(family, rank)
    a = np.asarray(state)
    triangular = family.startswith("TR")
    ports = TRIANGLE if triangular else PORTS[family]
    if a.ndim != len(ports[0]) or not a.size or (triangular and a.shape[-1] != 2):
        raise ValueError("Invalid box shape for this family.")
    if not np.isin(a, (0, 1)).all():
        raise ValueError("Use binary states.")
    if boundary not in ("P", "A0", "ST0", "R0C"):
        raise ValueError("Unknown boundary condition.")
    if boundary == "R0C" and (
        family in ("LN4", "HX6") or triangular or min(a.shape) < 2
    ):
        raise ValueError(
            "Reflection requires unit steps on orthogonal sides of length >= 2."
        )
    if triangular:
        tables = [forward(word[:3]), forward(word[3:])]
    elif family == "LN2F":
        tables = [tuple(i - 1 for i in word)]
    else:
        tables = [forward(word)]

    def target(x, v):
        y = tuple(i + d for i, d in zip(x, v))
        if boundary == "P":
            return tuple(i % n for i, n in zip(y, a.shape))
        if all(0 <= i < n for i, n in zip(y, a.shape)):
            return y
        return None

    out = np.zeros(a.shape, dtype=bool)
    for x in np.ndindex(a.shape):
        kind = x[-1] if triangular else 0
        offsets = ports if kind == 0 else tuple(tuple(-d for d in v) for v in ports)
        neighbours = [target(x, v) for v in offsets]
        k = sum(bool(a[y]) for y in neighbours if y is not None)
        if k == 0:
            out[x] = True
        elif a[x]:
            port = tables[kind][k - 1]
            y = neighbours[port]
            if y is not None:
                out[y] = True
            elif boundary == "ST0":
                out[x] = True
            elif boundary == "R0C":
                out[
                    tuple(
                        i + d if 0 <= i + d < n else i - d
                        for i, d, n in zip(x, offsets[port], a.shape)
                    )
                ] = True
    return out
