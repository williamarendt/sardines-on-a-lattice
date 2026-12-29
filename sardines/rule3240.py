"""Exact experiments for SCA1:SQ8:3240. Requires Python 3 and NumPy.

Coordinates: (row, column); rows increase downwards.
1 is black, 0 is white for ordinary states.
Finite defects instead store True at WHITE cells in an all-black background.
"""

import itertools
from collections import Counter, defaultdict

import numpy as np

RULE_ID = "SCA1:SQ8:3240"
N8 = tuple((r, c) for r in (-1, 0, 1) for c in (-1, 0, 1) if (r, c) != (0, 0))
Q1 = N8 + ((0, 0),)
PHI = ((0, 0), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1), (1, 0), (1, 1), (0, 1))
SEED_A = frozenset(((0, 0), (1, 1), (2, 0), (2, 2)))
SEED_B = frozenset(((0, 0), (1, 0), (1, 2), (2, 0), (2, 2)))
WHITE_SQUARE_SEED = frozenset(
    ((0, 2), (0, 5), (1, 1), (2, 1), (3, 0), (3, 1), (3, 4), (4, 0), (4, 4))
)


def step_torus(a):
    a = np.asarray(a, dtype=bool)
    if a.ndim != 2 or min(a.shape) < 5:
        raise ValueError("Use a two-dimensional torus with both sides >= 5.")
    count = np.zeros(a.shape, dtype=np.uint8)
    for offset in N8:
        count += np.roll(a, offset, axis=(0, 1))
    out = count == 0  # isolated black stays; zero-neighbour white is born
    for k in range(1, 9):
        out |= np.roll(a & (count == k), PHI[k], axis=(0, 1))
    return out


def step_torus_reference(a):
    """Independent direct particle-destination implementation."""
    a = np.asarray(a, dtype=bool)
    m, n = a.shape
    out = np.zeros(a.shape, dtype=bool)
    for r in range(m):
        for c in range(n):
            count = sum(bool(a[(r + dr) % m, (c + dc) % n]) for dr, dc in N8)
            if a[r, c]:
                dr, dc = PHI[count]
                out[(r + dr) % m, (c + dc) % n] = True
            elif count == 0:
                out[r, c] = True
    return out


def seed_details(black):
    """Finite black seed in an infinite all-white background.

    Output is all-black outside the finite white set Y minus I.
    """
    black = set(black)
    arrivals = set()
    for r, c in black:
        count = sum((r + dr, c + dc) in black for dr, dc in N8)
        dr, dc = PHI[count]
        arrivals.add((r + dr, c + dc))
    covered = {(r + dr, c + dc) for r, c in black for dr, dc in Q1}
    return arrivals, covered, covered - arrivals


def step_holes_set(white):
    """Exact infinite-plane update of a finite white defect set."""
    white = set(white)
    if not white:
        return set()
    hole_count = Counter((r + dr, c + dc) for r, c in white for dr, dc in N8)
    candidates = {
        (r + dr, c + 1 + dc) for r, c in white for dr in (-1, 0, 1) for dc in (-1, 0, 1)
    }
    out = set()
    for y in candidates:
        if hole_count[y] == 8:
            continue
        arrived = False
        for k in range(1, 9):
            dr, dc = PHI[k]
            source = (y[0] - dr, y[1] - dc)
            if source not in white and hole_count[source] == 8 - k:
                arrived = True
                break
        if not arrived:
            out.add(y)
    return out


def top_front(white):
    r0 = min(r for r, c in white)
    top = {c for r, c in white if r == r0}
    below = {c for r, c in white if r == r0 + 1}
    return r0, top, below


def top_front_prediction(top, below):
    dilated = {c + j for c in top for j in (0, 1, 2)}
    filled = {
        c
        for c in top
        if c + 1 not in top and c + 2 in top and {c, c + 1, c + 2} <= below
    }
    return dilated - filled


def holes_to_array(white):
    white = set(white)
    if not white:
        return np.zeros((0, 0), dtype=bool), (0, 0)
    r0 = min(r for r, c in white)
    r1 = max(r for r, c in white)
    c0 = min(c for r, c in white)
    c1 = max(c for r, c in white)
    a = np.zeros((r1 - r0 + 1, c1 - c0 + 1), dtype=bool)
    for r, c in white:
        a[r - r0, c - c0] = True
    return a, (r0, c0)


def array_to_holes(holes, origin):
    rr, cc = np.nonzero(holes)
    return set(zip((rr + origin[0]).tolist(), (cc + origin[1]).tolist()))


def _push_or(out, mask, dr, dc):
    height, width = out.shape
    sr = slice(max(0, -dr), min(height, height - dr))
    sc = slice(max(0, -dc), min(width, width - dc))
    tr = slice(max(0, dr), min(height, height + dr))
    tc = slice(max(0, dc), min(width, width + dc))
    out[tr, tc] |= mask[sr, sc]


def step_holes_array(holes, origin):
    """Exact all-black exterior, no torus approximation.

    A four-cell black halo supplies every required source and count.
    Only the proven possible defect region is retained.
    """
    if not holes.size:
        return holes.copy(), origin
    height, width = holes.shape
    a = np.ones((height + 8, width + 8), dtype=bool)
    a[4 : 4 + height, 4 : 4 + width] = np.logical_not(holes)
    padded = np.pad(a, 1, mode="constant", constant_values=True)
    count = np.zeros(a.shape, dtype=np.uint8)
    for dr, dc in N8:
        count += padded[1 + dr : 1 + dr + a.shape[0], 1 + dc : 1 + dc + a.shape[1]]
    out = count == 0
    for k in range(1, 9):
        _push_or(out, a & (count == k), *PHI[k])
    result = ~out[3:-3, 4:-2]
    origin = (origin[0] - 1, origin[1])
    rr, cc = np.nonzero(result)
    if not len(rr):
        return np.zeros((0, 0), dtype=bool), (0, 0)
    r0, r1, c0, c1 = rr.min(), rr.max(), cc.min(), cc.max()
    return (
        result[r0 : r1 + 1, c0 : c1 + 1].copy(),
        (origin[0] + int(r0), origin[1] + int(c0)),
    )


def verify():
    rng = np.random.default_rng(20261121)
    for _ in range(30):
        a = rng.random((9, 11)) < rng.uniform(0.05, 0.95)
        assert np.array_equal(step_torus(a), step_torus_reference(a))
    assert step_torus(np.zeros((9, 11), dtype=bool)).all()
    assert step_torus(np.ones((9, 11), dtype=bool)).all()

    counts = []
    holes = {(0, 0)}
    for t in range(11):
        counts.append(len(holes))
        r0, top, below = top_front(holes)
        assert r0 == -t and top == set(range(2 * t + 1))
        holes = step_holes_set(holes)
    assert counts[:6] == [1, 4, 13, 26, 45, 70]

    cells = tuple(itertools.product(range(3), repeat=2))
    front_cases = 0
    for mask in range(1, 512):
        white = {cells[i] for i in range(9) if (mask >> i) & 1}
        nxt = step_holes_set(white)
        r0, top, below = top_front(white)
        nr0, ntop, _ = top_front(nxt)
        assert nr0 == r0 - 1
        assert ntop == top_front_prediction(top, below)
        assert len(ntop) >= len(top) + 2
        assert max(ntop) == max(top) + 2
        rmin, rmax = min(r for r, c in white), max(r for r, c in white)
        cmin, cmax = min(c for r, c in white), max(c for r, c in white)
        assert all(rmin - 1 <= r <= rmax + 1 and cmin <= c <= cmax + 2 for r, c in nxt)
        array, origin = holes_to_array(white)
        array, origin = step_holes_array(array, origin)
        assert array_to_holes(array, origin) == nxt
        front_cases += 1
    array_cases = 0
    for _ in range(100):
        a = rng.random((7, 8)) < rng.uniform(0.05, 0.95)
        white = {(int(r) - 3, int(c) - 2) for r, c in zip(*np.nonzero(a))}
        if not white:
            continue
        array, origin = holes_to_array(white)
        array, origin = step_holes_array(array, origin)
        assert array_to_holes(array, origin) == step_holes_set(white)
        array_cases += 1

    classes = defaultdict(list)
    for mask in range(512):
        black = {cells[i] for i in range(9) if (mask >> i) & 1}
        classes[frozenset(seed_details(black)[2])].append(mask)
    assert len(classes) == 510
    sizes = Counter(map(len, classes.values()))
    assert dict(sizes) == {1: 508, 2: 2}
    ia, ya, ha = seed_details(SEED_A)
    ib, yb, hb = seed_details(SEED_B)
    assert ha == hb
    assert ib == ia | {(0, 3)} and yb == ya | {(0, 3)}
    assert {(i, j) for i in range(1, 5) for j in range(1, 5)} <= seed_details(
        WHITE_SQUARE_SEED
    )[2]
    common_macro_image = None
    for choices in itertools.product((0, 1), repeat=4):
        a = np.zeros((10, 10), dtype=bool)
        for q, choice in enumerate(choices):
            tr, tc = divmod(q, 2)
            for r, c in SEED_A if choice == 0 else SEED_B:
                a[5 * tr + r + 1, 5 * tc + c + 1] = True
        image = step_torus(a)
        if common_macro_image is None:
            common_macro_image = image
        assert np.array_equal(image, common_macro_image)

    for choices in itertools.product((0, 1), repeat=4):
        a = np.zeros((6, 12), dtype=bool)
        for q, choice in enumerate(choices):
            tr, tc = divmod(q, 2)
            for c in (0, 2, 4) if choice == 0 else (0, 3):
                a[3 * tr, 6 * tc + c] = True
        assert np.array_equal(a, step_torus(a))
    for spacing, size in ((3, 9), (2, 10)):
        a = np.zeros((size, size), dtype=bool)
        a[::spacing, ::spacing] = True
        assert np.array_equal(a, step_torus(a))
    strip_periods = []
    for copies in range(1, 11):
        word = np.array([1, 1, 0] * copies + [1, 1, 0, 0], dtype=bool)
        n = len(word)
        assert all(not np.array_equal(word, np.roll(word, j)) for j in range(1, n))
        a = np.tile(word, (6, 1))
        assert np.array_equal(step_torus(a), np.roll(a, -1, axis=1))
        strip_periods.append(n)

    return {
        "rule": RULE_ID,
        "status": "passed",
        "independent_torus_comparisons": 30,
        "exhaustive_nonempty_3x3_defects": front_cases,
        "additional_array_set_comparisons": array_cases,
        "initial_single_hole_counts": counts,
        "finite_3x3_black_seeds": 512,
        "distinct_one_step_images": 510,
        "seed_image_multiplicities": dict(sizes),
        "macro_preimage_choices_verified": 16,
        "fixed_macro_choices_verified": 16,
        "white_4x4_reachability_witness_black_count": len(WHITE_SQUARE_SEED),
        "travelling_strip_periods_verified": strip_periods,
    }
