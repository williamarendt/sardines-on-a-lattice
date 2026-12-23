"""Checks of periodic backgrounds and column waves. Python 3 + NumPy; exact arithmetic."""

import itertools
from collections import Counter

import numpy as np

from sardines.defects import PeriodicBackground
from sardines.line import holes_step as hole_step
from sardines.line import local as column_local
from sardines.rule3240 import N8, step_torus


def verify():
    rng = np.random.default_rng(324003)
    local_cases = 0
    for b in itertools.product((0, 1), repeat=7):
        if column_local(*b[:5]) == bool(b[2]) and column_local(*b[1:6]) == bool(b[3]):
            out = column_local(*b[2:])
            if out != bool(b[4]):
                assert b[4] == 0 and out
        local_cases += 1

    background_steps = 0
    tiles = [
        [[1, 0], [0, 0]],
        [[1, 0, 0], [0, 0, 0], [0, 0, 0]],
        [[1, 0], [0, 1]],
        [[1, 0]],
        [[1, 0, 0]],
        [[1, 1, 0]],
        [[1, 1, 0, 0]],
        [[1, 1, 1, 0]],
        [[1], [0]],
        [[1], [0], [0]],
        [[1], [1], [0]],
    ]
    for tile in tiles:
        bg = PeriodicBackground(tile)
        h, w = bg.shape
        repeats = ((80 + h - 1) // h, (80 + w - 1) // w)
        for _ in range(4):
            errors = {
                (int(r) + 30, int(c) + 30) for r, c in rng.integers(0, 5, size=(7, 2))
            }
            a = np.tile(bg.tiles[0], repeats)
            for q in errors:
                a[q] ^= True
            for t in range(8):
                a = step_torus(a)
                errors = bg.step(errors, t)
                expected = np.tile(bg.tiles[(t + 1) % bg.period], repeats)
                for q in errors:
                    expected[q] ^= True
                assert np.array_equal(a, expected)
                background_steps += 1

    erasure_cases = 0
    minimum_redundancies = Counter()
    for _ in range(60):
        h, w = 9, 10
        points = list(itertools.product(range(h), range(w)))
        rng.shuffle(points)
        code = set()
        for r, c in points:
            if not any(((r + dr) % h, (c + dc) % w) in code for dr, dc in N8):
                code.add((r, c))
        a = np.zeros((h, w), bool)
        for q in code:
            a[q] = True
        assert np.array_equal(step_torus(a), a)
        deleted = {q for q in code if rng.random() < 0.4}
        initial = a.copy()
        for q in deleted:
            initial[q] = False
        predicted = a.copy()
        degrees = {}
        for r, c in points:
            if (r, c) not in code:
                neighbours = {((r + dr) % h, (c + dc) % w) for dr, dc in N8} & code
                assert neighbours
                degrees[r, c] = len(neighbours)
                if neighbours <= deleted:
                    predicted[r, c] = True
        assert np.array_equal(step_torus(initial), predicted)
        assert min(degrees.values()) <= 2
        minimum_redundancies[min(degrees.values())] += 1
        erasure_cases += 1

    holes = {0}
    for t in range(1, 101):
        holes = hole_step(holes)
        assert holes == set(range(1, 2 * t, 2)) | {2 * t}

    # Explicit two-deletion failure vs arbitrarily many separated deletions.
    bg = np.zeros((12, 12), bool)
    bg[::2, ::2] = True
    adjacent = bg.copy()
    adjacent[4, 4] = False
    adjacent[4, 6] = False
    adjacent_out = step_torus(adjacent)
    assert adjacent_out[4, 5] and not bg[4, 5]
    separated = bg.copy()
    for r in range(6):
        for c in range(6):
            if (r + c) % 2 == 0:
                separated[2 * r, 2 * c] = False
    assert np.array_equal(step_torus(separated), bg)

    report = {
        "status": "passed",
        "local_seven_bit_windows": local_cases,
        "sparse_periodic_background_multistep_checks": background_steps,
        "random_maximal_independent_backgrounds": erasure_cases,
        "minimum_white_neighbour_redundancies": dict(minimum_redundancies),
        "single_column_exact_times_checked": 100,
        "two_adjacent_deletions_fail": True,
        "checkerboard_of_coarse_deletions_restores": True,
    }
    return report
