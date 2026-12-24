"""Local lemmas, labelled rings and finite-wall checks. No stochastic tests."""

from itertools import product
from functools import lru_cache
import numpy as np
from sardines.channel import step, frontier, fixed_interval, vector_step

WALLS = ("A0", "ST0", "R0C")


def binary(n):
    return product((0, 1), repeat=n)


def string(x):
    return "".join(map(str, x))


def bits(i, n):
    return tuple(i >> j & 1 for j in range(n))


def pinned(rule, bit):
    """Maximal neighbouring flip counts while one site is constant.
    Use all causal windows and discard only self-loops of zero weight.
    """
    from collections import deque

    width = 5 + 2 * bit
    mid = width // 2
    triples = set()
    for x in binary(width + 8):
        if x[mid + 4] != bit:
            continue
        y = step(x, rule, "A0")[2:-2]
        if y[mid + 2] != bit:
            continue
        z = step(y, rule, "A0")[2:-2]
        if z[mid] == bit:
            triples.add((x[4:-4], y[2:-2], z))
    vertices = {v for a, b, c in triples for v in ((a, b), (b, c))}
    out = {v: [] for v in vertices}
    indegree = {v: 0 for v in vertices}
    loops = 0
    for a, b, c in triples:
        if a == b == c:
            loops += 1
        else:
            out[a, b].append((b, c))
            indegree[b, c] += 1
    offsets = (-2, -1, 1, 2)

    def differences(v):
        return [int(v[0][mid + d] != v[1][mid + d]) for d in offsets]

    best = {v: differences(v) for v in vertices}
    queue = deque(v for v in vertices if not indegree[v])
    visited = 0
    while queue:
        v = queue.popleft()
        visited += 1
        for u in out[v]:
            best[u] = [
                max(old, prior + extra)
                for old, prior, extra in zip(best[u], best[v], differences(u))
            ]
            indegree[u] -= 1
            if not indegree[u]:
                queue.append(u)
    assert visited == len(vertices), "directed cycle after removing loops"
    maxima = list(map(max, zip(*best.values())))
    assert max(maxima) <= (5 if rule == "G" else 3)
    return dict(
        rule=rule,
        bit=bit,
        width=width,
        vertices=len(vertices),
        edges=len(triples),
        loops=loops,
        removed=visited,
        offsets=offsets,
        flips=maxima,
    )


def local_lemmas():
    pre = [
        string(x)
        for x in binary(9)
        if "0000" not in string(x[2:7]) and step(x, "G", "A0")[2:7] == (1,) * 5
    ]
    assert len(pre) == 6 and all(w.startswith("11111") for w in pre)
    checks = {}
    for b in WALLS:
        # No output begins with six ones after the first tick. Eight sites
        # suffice; for n<8 use the true length.
        for n in range(6, 9):
            for x in binary(n):
                if "0000" not in "0" + string(x) + ("0" if n < 8 else ""):
                    assert step(x, "G", b)[:6] != (1,) * 6
        times = []
        for j in range(2, 7):
            m = 0
            for prefix in binary(j - 2):
                x = prefix + (1, 1)
                if "0000" in "0" + string(x) + "0":
                    continue
                t = 0
                while True:
                    y = step(x, "G", b)
                    if x == y:
                        assert (b == "R0C" and x == (1, 1)) or (b == "ST0" and x == (1, 1, 1))
                        break
                    if frontier(y) < j:
                        break
                    t += 1
                    x = y
                    assert t <= 3
                m = max(m, t)
            times.append(m)
        checks[b] = times
    return dict(
        predecessors=pre, holds=checks, pinned=[pinned(r, b) for r in ("G", "U") for b in (0, 1)]
    )


def walls(n):
    N = 1 << n
    x = np.arange(N, dtype=np.int32)
    rows = []
    for rule in ("G", "U"):
        for boundary in WALLS:
            f = vector_step(x, n, rule, boundary)
            fixed = np.flatnonzero(f == x)
            h = [1, 1, 2]
            for i in range(3, n + 1):
                h.append(h[i - 2] + h[i - 3])
            r = 2 if boundary == "R0C" else 3 if rule == "G" and boundary == "ST0" else n + 1
            assert len(fixed) == h[n] + (0 if r > n else 1 if r == n else h[n - r - 1])
            if n <= 12:
                for i, k in enumerate(f):
                    b = bits(i, n)
                    assert step(b, rule, boundary) == bits(int(k), n)
                    assert fixed_interval(b, rule, boundary) == (i == k)
            a = x
            t = 0
            while True:
                y = f[a]
                if np.array_equal(a, y):
                    break
                # Find a witness on the last nontrivial step only.
                prev = a
                a = y
                t += 1
                assert t <= ((7 * n + 1) // 2 if rule == "G" else n + 1)
            assert t >= n - 3
            who = int(np.argmax(prev != a))
            if rule == "U":
                assert t == ((1 if n == 2 else n - n % 2) if boundary == "R0C" else n + n % 2)
                assert prev[0] != a[0]
            rows.append((n, rule, boundary, N, len(fixed), t, string(bits(who, n))))
    return rows


@lru_cache(None)
def gapcount(n, steps):
    # Mark a cell of the first block, or equivalently trace the gap graph.
    if n == 0:
        return 1
    return sum(gapcount(n - j, steps) for j in steps if n >= j)


def labelled(n, steps):
    return sum(j * gapcount(n - j, steps) for j in steps if n >= j)


def trace_counts(adj, nmax):
    nodes = sorted({i for i, j in adj})
    idx = {v: i for i, v in enumerate(nodes)}
    edges = [[] for _ in nodes]
    for a, b in adj:
        edges[idx[a]].append(idx[b])
    mat = [[int(i == j) for j in nodes] for i in nodes]
    counts = [0]
    for _ in range(nmax):
        mat = [
            mat[s[0]] if len(s) == 1 else list(map(sum, zip(*(mat[i] for i in s)))) for s in edges
        ]
        counts.append(sum(row[i] for i, row in enumerate(mat)))
    return counts


def ring(n, counts):
    x = np.arange(1 << n, dtype=np.int32)
    common = None
    period = []
    for rule in ("G", "U"):
        f = vector_step(x, n, rule, "P")
        if n <= 10:
            for i, k in enumerate(f):
                assert step(bits(i, n), rule, "P") == bits(int(k), n)
        fixed = f == x
        hit = f[f] == f
        assert np.array_equal(hit[f], hit)
        assert fixed.sum() == 1 + labelled(n, (2, 3))
        assert hit.sum() == 2 + labelled(n, (2, 3, 4))
        if common is None:
            common = hit
        else:
            assert np.array_equal(common, hit)
        if rule == "G":
            y = x
            marked = np.zeros(len(x), dtype=bool)
            for p in range(1, 13):
                y = f[y]
                on = y == x
                period.append(int((on & ~marked).sum()))
                assert period[-1] == counts[p][n], (n, p, period[-1], counts[p][n])
                marked |= on
        else:
            y = x
            for _ in range(4 * n):
                y = f[y]
            assert np.all(fixed[y] | (f[y] == ((y >> 1) | ((y & 1) << (n - 1)))))
    return (n, int(fixed.sum()), int(hit.sum()), *period)
