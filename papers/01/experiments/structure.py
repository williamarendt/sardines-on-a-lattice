"""Finite certificates for strip orbits, spatial constraints and perfect codes.

Python 3 + NumPy only. Optional full enumeration concerns column-uniform
states, NOT all states of a two-dimensional torus.
"""

import csv
import itertools
import json
import math
from collections import Counter, deque
from pathlib import Path

import numpy as np

from sardines.cycles import find_cycle
from sardines.rule3240 import SEED_A, step_torus

TRAVEL = np.array(
    [[0, 1, 0, 0], [0, 0, 1, 0], [1, 0, 0, 1], [1, 0, 0, 0]], dtype=object
)
FIXED = np.array([[0, 1, 0], [1, 0, 1], [1, 0, 0]], dtype=object)


from sardines.line import local as column_local
from sardines.line import step as column_step


def cyclic_runs(word, black_length):
    if all(word) or not any(word):
        return False
    n = len(word)
    first = next(i for i in range(n) if word[i] and not word[(i - 1) % n])
    j = first
    while True:
        ones = 0
        while word[j % n]:
            ones += 1
            j += 1
        zeros = 0
        while not word[j % n]:
            zeros += 1
            j += 1
        if ones != black_length or zeros not in (1, 2):
            return False
        if j == first + n:
            return True
        assert j < first + n


def constraint_graph(target):
    matrix = np.zeros((16, 16), dtype=object)
    for bits in itertools.product((0, 1), repeat=5):
        if column_local(*bits) == bits[target]:
            x = sum(bits[i] << (3 - i) for i in range(4))
            y = sum(bits[i + 1] << (3 - i) for i in range(4))
            matrix[x, y] = 1
    reach = np.array(matrix, dtype=bool) | np.eye(16, dtype=bool)
    for k in range(16):
        reach |= reach[:, k, None] & reach[None, k, :]
    unseen = set(range(16))
    components = []
    while unseen:
        v = min(unseen)
        component = sorted(w for w in unseen if reach[v, w] and reach[w, v])
        unseen.difference_update(component)
        if len(component) > 1 or matrix[v, v]:
            components.append(
                {
                    "states": [format(x, "04b") for x in component],
                    "adjacency": [
                        [int(matrix[x, y]) for y in component] for x in component
                    ],
                }
            )
    return matrix, components


def mobius(n):
    sign = 1
    p = 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            sign = -sign
            if n % p == 0:
                return 0
            while n % p == 0:
                n //= p
        p += 1
    return -sign if n > 1 else sign


def trace_power(matrix, n):
    return int(np.trace(np.linalg.matrix_power(matrix, n)))


def minimum_code_family(q):
    if q % 3 or q < 6:
        raise ValueError("Use q >= 6 divisible by 3.")
    t = q // 3
    result = set()
    for a in range(3):
        for phases in itertools.product(range(3), repeat=t):
            points = [
                (a + 3 * i, (phases[i] + 3 * j) % q) for i in range(t) for j in range(t)
            ]
            for transpose in (False, True):
                mask = 0
                for r, c in points:
                    if transpose:
                        r, c = c, r
                    mask |= 1 << (q * r + c)
                result.add(mask)
    return result


def balls(q):
    return [
        sum(
            1 << (q * ((r + dr) % q) + (c + dc) % q)
            for dr in (-1, 0, 1)
            for dc in (-1, 0, 1)
        )
        for r in range(q)
        for c in range(q)
    ]


def verify_and_export(destination):
    destination = Path(destination)
    destination.mkdir(parents=True, exist_ok=True)
    assert np.array_equal(
        np.linalg.matrix_power(TRAVEL, 4), TRAVEL + np.eye(4, dtype=object)
    )
    assert np.array_equal(
        np.linalg.matrix_power(FIXED, 3), FIXED + np.eye(3, dtype=object)
    )
    primitive_at = next(
        k for k in range(1, 30) if (np.linalg.matrix_power(TRAVEL, k) > 0).all()
    )
    graph_results = {}
    for name, target in (("fixed", 2), ("left_shift", 3), ("right_shift", 1)):
        matrix, components = constraint_graph(target)
        graph_results[name] = {
            "cyclic_components": components,
            "adjacency_16": matrix.astype(int).tolist(),
        }
        if name != "right_shift":
            small = FIXED if name == "fixed" else TRAVEL
            for n in range(1, 41):
                assert trace_power(matrix, n) == 1 + trace_power(small, n)
    periodic_words_checked = 0
    for n in range(5, 15):
        fixed_count = travel_count = 0
        for word in itertools.product((0, 1), repeat=n):
            out = column_step(word)
            fixed = out == word
            left = out == word[1:] + word[:1]
            assert fixed == (all(word) or cyclic_runs(word, 1))
            assert left == (all(word) or cyclic_runs(word, 2))
            right = out == word[-1:] + word[:-1]
            right_pattern = n % 4 == 0 and any(
                word == tuple(int("1110"[(k + phase) % 4]) for k in range(n))
                for phase in range(4)
            )
            assert right == (all(word) or right_pattern)
            fixed_count += fixed
            travel_count += left
            periodic_words_checked += 1
        assert fixed_count == 1 + trace_power(FIXED, n)
        assert travel_count == 1 + trace_power(TRAVEL, n)
    count_rows = []
    for n in range(1, 41):
        pn = trace_power(TRAVEL, n)
        exact = sum(
            mobius(n // d) * trace_power(TRAVEL, d)
            for d in range(1, n + 1)
            if n % d == 0
        )
        assert exact >= 0 and exact % n == 0
        count_rows.append(
            {
                "n": n,
                "travel_period_dividing_n": pn,
                "travel_exact_period_n": exact,
                "travel_orbits_exact_period_n": exact // n,
                "column_fixed_states_including_all_black": 1 + trace_power(FIXED, n),
            }
        )
    with (destination / "symbolic_counts.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=count_rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(count_rows)

    code_rows = []
    for q in (6, 9, 12, 15):
        family = minimum_code_family(q)
        assert len(family) == 6 * 3 ** (q // 3) - 9
        local_balls = balls(q)
        full = (1 << (q * q)) - 1
        for code in family:
            assert code.bit_count() == q * q // 9
            cover = 0
            for x in range(q * q):
                if (code >> x) & 1:
                    assert cover & local_balls[x] == 0
                    cover |= local_balls[x]
            assert cover == full
        code_rows.append(
            {"q": q, "minimum_black_count": q * q // 9, "generated_codes": len(family)}
        )
    exhaustive6 = set()
    local_balls = balls(6)
    for positions in itertools.combinations(range(36), 4):
        cover = 0
        for x in positions:
            if cover & local_balls[x]:
                break
            cover |= local_balls[x]
        else:
            assert cover == (1 << 36) - 1
            exhaustive6.add(sum(1 << x for x in positions))
    assert exhaustive6 == minimum_code_family(6)
    known = []
    fixtures = [
        ("all_black", np.ones((6, 6), bool), 0, 1),
        ("all_white", np.zeros((6, 6), bool), 1, 1),
        ("checkerboard", np.indices((6, 6)).sum(axis=0) % 2 == 0, 0, 2),
        ("strip_period7", np.tile([1, 1, 0, 1, 1, 0, 0], (6, 1)), 0, 7),
    ]
    a = np.zeros((5, 5), bool)
    for r, c in SEED_A:
        a[r + 1, c + 1] = True
    fixtures.append(("seed_A_5x5", a, 277, 5))
    for name, a, mu, period in fixtures:
        result, _ = find_cycle(a, max_evaluations=10000)
        assert result["status"] == "proved"
        assert result["transient_mu"] == mu
        assert result["minimal_period_p"] == period
        result.pop("elapsed_seconds")
        known.append({"name": name, **result})
    for n in (5, 11, 12):
        graph = enumerate_strip(n)
        x = graph["longest_cycle_words_lsb_is_column0"][0]
        state = np.tile([(x >> j) & 1 for j in range(n)], (6, 1))
        result, _ = find_cycle(state, max_evaluations=10000)
        assert result["status"] == "proved"
        assert result["transient_mu"] == 0
        assert result["minimal_period_p"] == graph["maximum_period"]
    unknown, _ = find_cycle(a, max_evaluations=1)
    assert unknown["status"] == "unknown"
    rng = np.random.default_rng(20261121)
    mixed_checks = 0
    for _ in range(100):
        a = rng.random((6, 7)) < rng.uniform(0.05, 0.95)
        if a.any() and not a.all():
            out = step_torus(a)
            assert out.any() and not out.all()
            mixed_checks += 1
    report = {
        "status": "passed",
        "periodic_words_checked": periodic_words_checked,
        "primitive_travel_matrix_exponent": primitive_at,
        "minimum_code_generations": code_rows,
        "exhaustive_6x6_weight4_inputs": 58905,
        "exhaustive_6x6_perfect_codes": len(exhaustive6),
        "brent_known_cases": known,
        "brent_budget_exhaustion_test": "passed",
        "mixed_state_random_checks": mixed_checks,
        "sources": {
            "perfect_code_classification": "https://arxiv.org/abs/1512.05908",
            "symbolic_dynamics": "https://s-schmieding.github.io/SDnotes.pdf",
            "brent": "https://maths-people.anu.edu.au/~brent/pd/rpb051i.pdf",
        },
    }
    (destination / "constraint_graphs.json").write_text(
        json.dumps(graph_results, indent=2) + "\n"
    )
    (destination / "structure.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


def enumerate_strip(n):
    if not 5 <= n <= 24:
        raise ValueError("This implementation supports 5 <= n <= 24.")
    size = 1 << n
    mask = size - 1
    words = np.arange(size, dtype=np.uint32)

    def left(a, k):
        return ((a << k) | (a >> (n - k))) & mask

    def right(a, k):
        return ((a >> k) | (a << (n - k))) & mask

    nxt = (
        (~left(words, 1) & ~right(words, 1))
        | (right(words, 1) & (words ^ right(words, 2)))
        | (left(words, 2) & left(words, 1) & words)
    ) & mask
    indegree = np.bincount(nxt, minlength=size).astype(np.int32)
    depth = np.zeros(size, dtype=np.uint32)
    queue = deque(np.flatnonzero(indegree == 0).tolist())
    while queue:
        x = queue.popleft()
        y = int(nxt[x])
        if depth[y] < depth[x] + 1:
            depth[y] = depth[x] + 1
        indegree[y] -= 1
        if indegree[y] == 0:
            queue.append(y)
    cyclic = np.flatnonzero(indegree > 0)
    visited = np.zeros(size, dtype=bool)
    histogram = Counter()
    kinds = Counter()
    longest = []
    for start in cyclic:
        if visited[start]:
            continue
        orbit = []
        x = int(start)
        while not visited[x]:
            visited[x] = True
            orbit.append(x)
            x = int(nxt[x])
        histogram[len(orbit)] += 1
        if len(orbit) > len(longest):
            longest = orbit
        if len(orbit) == 1:
            kind = "fixed"
        elif all(nxt[x] == right(np.uint32(x), 1) for x in orbit):
            kind = "left_shift"
        elif all(nxt[x] == left(np.uint32(x), 1) for x in orbit):
            kind = "right_shift"
        else:
            kind = "other"
        kinds[kind] += 1
    assert sum(p * count for p, count in histogram.items()) == len(cyclic)
    assert histogram[1] == 1 + trace_power(FIXED, n)
    start = longest[0]
    rotations = {}
    for v in range(n):
        rotations.setdefault(int(left(np.uint32(start), v)), v)
    spatial_period = next(
        (v for v in range(1, n) if left(np.uint32(start), v) == start), n
    )
    relative_period, translation = next(
        (k, rotations[longest[k % len(longest)]])
        for k in range(1, len(longest) + 1)
        if longest[k % len(longest)] in rotations
    )
    assert len(longest) == relative_period * spatial_period // math.gcd(
        spatial_period, translation
    )
    return {
        "width": n,
        "states": size,
        "maximum_transient": int(depth[cyclic].max()),
        "maximum_period": max(histogram),
        "fixed_points": histogram[1],
        "number_of_cycles": sum(histogram.values()),
        "cyclic_states": len(cyclic),
        "period_histogram": dict(sorted(histogram.items())),
        "cycle_kinds": dict(kinds),
        "longest_cycle_words_lsb_is_column0": longest,
        "longest_cycle_minimal_relative_period": relative_period,
        "longest_cycle_translation_columns": translation,
        "longest_cycle_minimal_spatial_period": spatial_period,
    }
