"""Count deletion-only preimages of the even sublattice."""

import math

import numpy as np

from sardines.rule3240 import step_torus


def independent(mask, h, w):
    return all(
        not (
            mask >> (r * w + c) & 1
            and (
                mask >> (r * w + (c + 1) % w) & 1 or mask >> (((r + 1) % h) * w + c) & 1
            )
        )
        for r in range(h)
        for c in range(w)
    )


def count_independent(h, w):
    allowed = [
        x
        for x in range(1 << w)
        if not (x & (((x << 1) | (x >> (w - 1))) & ((1 << w) - 1)))
    ]
    matrix = np.array(
        [[int(not (a & b)) for b in allowed] for a in allowed], dtype=object
    )
    return int(np.trace(np.linalg.matrix_power(matrix, h)))


def run():
    checked = 0
    counts = []
    for h, w in [(3, 3), (3, 4)]:
        bg = np.zeros((2 * h, 2 * w), bool)
        bg[::2, ::2] = True
        total = 0
        for mask in range(1 << (h * w)):
            a = bg.copy()
            for r in range(h):
                for c in range(w):
                    if mask >> (r * w + c) & 1:
                        a[2 * r, 2 * c] = False
            restored = np.array_equal(step_torus(a), bg)
            assert restored == independent(mask, h, w)
            total += restored
            checked += 1
        assert total == count_independent(h, w)
        counts.append(
            {"coarse_rows": h, "coarse_columns": w, "one_step_erasure_preimages": total}
        )
    for n in (4, 5, 6, 8, 10):
        count = count_independent(n, n)
        counts.append(
            {
                "coarse_rows": n,
                "coarse_columns": n,
                "one_step_erasure_preimages": count,
                "bits_per_original_cell": math.log2(count) / (4 * n * n),
            }
        )
    report = {"exhaustive_erasure_inputs": checked, "counts": counts}
    return report
