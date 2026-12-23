"""Finite recurrent tiles and one-cell perturbations."""

import numpy as np

from sardines.defects import PeriodicBackground
from sardines.rule3240 import step_torus


def survey():
    bgs = {
        "square2": [[1, 0], [0, 0]],
        "square3": [[1, 0, 0], [0, 0, 0], [0, 0, 0]],
        "checkerboard": [[1, 0], [0, 1]],
        "columns10": [[1, 0]],
        "columns100": [[1, 0, 0]],
        "columns110": [[1, 1, 0]],
        "columns1100": [[1, 1, 0, 0]],
        "columns1110": [[1, 1, 1, 0]],
        "rows10": [[1], [0]],
        "rows100": [[1], [0], [0]],
        "rows110": [[1], [1], [0]],
    }
    results = []
    rng = np.random.default_rng(324003)
    for name, tile in bgs.items():
        bg = PeriodicBackground(tile)
        h, w = bg.shape
        torus = np.tile(bg.tiles[0], (max(8, 20 // h), max(8, 20 // w)))
        for _ in range(8):
            er = {(int(r) + 5, int(c) + 5) for r, c in rng.integers(0, 6, size=(8, 2))}
            actual = torus.copy()
            for q in er:
                actual[q] ^= True
            target = np.tile(
                bg.tiles[1 % bg.period], (torus.shape[0] // h, torus.shape[1] // w)
            )
            erout = bg.step(er)
            expected = target.copy()
            for q in erout:
                expected[q] ^= True
            assert np.array_equal(step_torus(actual), expected)
        for r in range(h):
            for c in range(w):
                result = bg.explore({(r, c)}, steps=100, limit=2000)
                results.append({"background": name, "initial_error": [r, c], **result})
    assert (
        len(results) == 41
        and sum(item["status"] == "size_limit" for item in results) == 40
    )
    assert results[0]["status"] == "healed" and results[0]["time"] == 1
    return results
