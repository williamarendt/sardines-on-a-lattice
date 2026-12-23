"""Small witnesses and reproducible finite samples. Coordinates start at zero."""

import numpy as np

from sardines import rule3240 as rule


def run():
    state = np.zeros((5, 5), bool)
    for i, j in rule.SEED_A:
        state[i + 1, j + 1] = 1
    first = {}
    history = []
    while state.tobytes() not in first:
        first[state.tobytes()] = len(history)
        history.append(state)
        state = rule.step_torus_reference(state)
    mu = first[state.tobytes()]
    cycle = history[mu:]
    assert (mu, len(cycle)) == (277, 5) and all(a.sum() == 7 for a in cycle)
    assert not any(
        np.array_equal(cycle[1], np.roll(cycle[0], (i, j), axis=(0, 1)))
        for i, j in np.ndindex((5, 5))
    )
    segment = {(i, 0) for i in range(61)}
    checks = 0
    for t in range(9):
        for r in range(2 * t, 61 - 2 * t):
            assert {c for i, c in segment if i == r} == set(range(1, 2 * t, 2)) | {
                2 * t
            }
            checks += 1
        segment = rule.step_holes_set(segment)
    return {
        "seed_A": sorted(rule.SEED_A),
        "seed_B": sorted(rule.SEED_B),
        "white_square_seed": sorted(rule.WHITE_SQUARE_SEED),
        "white_square_inclusive": [[1, 1], [4, 4]],
        "padded_A": history[0].astype(int).tolist(),
        "common_output": history[1].astype(int).tolist(),
        "torus_transient": mu,
        "torus_cycle": [a.astype(int).tolist() for a in cycle],
        "translations_to_next_state": [],
        "segment_length": 61,
        "central_rows_checked": checks,
    }


def random_tori():
    """Reflect each sampled input to retain the coordinate convention of the survey."""
    rng = np.random.Generator(np.random.PCG64(20261111))
    rows = []
    for n in (8, 16, 32):
        for p in (0.1, 0.5, 0.9):
            a = (rng.random((n, n)) < p)[:, ::-1]
            initial = ["".join(str(int(bit)) for bit in row) for row in a]
            seen = set()
            counts = []
            for t in range(2001):
                assert a.tobytes() not in seen
                seen.add(a.tobytes())
                if t >= 1801:
                    counts.append(int(a.sum()))
                if t < 2000:
                    a = rule.step_torus(a)
            rows.append(
                dict(
                    side=n,
                    p=p,
                    initial=initial,
                    distinct=len(seen),
                    minimum_tail_count=min(counts),
                    maximum_tail_count=max(counts),
                )
            )
    return rows
