"""Compute the full time-p graph by overlapping five-column strips.
With --independent the row filter uses four consecutive rows and the
cell update uses explicit source transport, instead of the Boolean rule.
"""

from collections import defaultdict
from functools import reduce
from operator import or_
import numpy as np
from sardines.channel import step


def local_rows(independent):
    # Five central cells at h successive times. Exact causal padding.
    h = 4 if independent else 3
    n = 5 + 4 * (h - 1)
    values = set()
    if independent:
        for i in range(1 << n):
            a = tuple((i >> j) & 1 for j in range(n))
            rows = []
            for t in range(h):
                j = (len(a) - 5) // 2
                rows.append(sum(b << q for q, b in enumerate(a[j : j + 5])))
                if t + 1 < h:
                    a = step(a, "G", "A0")[2:-2]
            values.add(tuple(rows))
    else:
        for i in range(1 << n):
            rows = []
            for j in (4, 2, 0):
                rows.append((i >> j) & 31)
                a, b, c, d = i >> 1, i >> 2, i >> 3, i >> 4
                i = (~a & ~c) | (c & (b ^ d)) | (i & a & b)
            values.add(tuple(rows))
    return sorted(values)


def stack(rows, p):
    # A closed walk of length p with a specified starting position is one
    # ordered p-tuple of five-bit rows, including when p < len(rows[0]).
    inc = defaultdict(list)
    for r in rows:
        inc[r[1:]].append(r[:-1])

    def visit(node, d, bits):
        if d == 0:
            yield bits
            return
        for nxt in choices[d].get(node, ()):
            yield from visit(nxt, d - 1, (bits << 5) | node[0])

    for start in sorted(inc):
        choices = [{}]
        valid = {start}
        for d in range(1, p + 1):
            pred = defaultdict(list)
            for v in valid:
                for u in inc.get(v, ()):
                    pred[u].append(v)
            choices.append(pred)
            valid = pred
        if start in valid:
            yield from visit(start, p, 0)


def edges(rows, p):
    w = np.fromiter(stack(rows, p), dtype=np.int64)
    mask = sum(15 << (5 * t) for t in range(p))
    # Leftmost column in the low bit of each group of five.
    source = w & mask
    target = (w >> 1) & mask
    del w
    sizes = [len(source)]
    while len(source):
        keep = np.isin(source, target, kind="sort") & np.isin(target, source, kind="sort")
        if keep.all():
            break
        source, target = source[keep], target[keep]
        sizes.append(len(source))
    pairs = sorted(zip(source.tolist(), target.tolist()))
    assert len(pairs) == len(set(pairs))
    return pairs, sizes


def rotate(v, p):
    return ((v << 5) & ((1 << (5 * p)) - 1)) | (v >> (5 * (p - 1)))


def order(v, p):
    w = v
    for t in range(1, p + 1):
        w = rotate(w, p)
        if w == v:
            return t
    raise AssertionError()


def reachable(v, adj):
    found = {v}
    todo = [v]
    while todo:
        i = todo.pop()
        for j in adj[i]:
            if j not in found:
                found.add(j)
                todo.append(j)
    return found


def components(adj):
    inv = {v: [] for v in adj}
    for v in adj:
        for u in adj[v]:
            inv[u].append(v)
    left = set(adj)
    while left:
        v = min(left)
        g = reachable(v, adj) & reachable(v, inv)
        left -= g
        if len(g) > 1 or v in adj[v]:
            yield g


def lengths(g, adj, p):
    vertices = sorted(g)
    rank = {v: i for i, v in enumerate(vertices)}
    ind = [[rank[u] for u in adj[v] if u in g] for v in vertices]
    m = len(g)
    a = [1 << j for j in range(m)]
    hits = [[] for _ in range(m)]
    for k in range(1, 121):
        a = [reduce(or_, (a[i] for i in row)) for row in ind]
        for i, z in enumerate(a):
            if z & (1 << i):
                hits[i].append(k)
    support = set().union(*hits)
    threshold = 1 + max(set(range(1, 121)) - support)
    # One vertex supports r and threshold,...,threshold+r-1, hence the tail.
    i = next(
        i
        for i, h in enumerate(hits)
        if h and threshold + min(h) <= 121 and set(range(threshold, threshold + min(h))) <= set(h)
    )
    assert threshold == {4: 24, 8: 87}[p]
    return dict(
        tail=threshold,
        below=sorted(t for t in support if t < threshold),
        vertex=str(vertices[i]),
        return_length=min(hits[i]),
    )


def word(nodes, p):
    return "".join(str((v >> (5 * (p - 1))) & 1) for v in nodes)


def check_word(s, p):
    n = len(s)
    x = tuple(map(int, s))
    assert not any(x[i:] + x[:i] == x for i in range(1, n))
    y = x
    for t in range(1, p + 1):
        y = step(y)
        assert (y == x) == (t == p)


def analyse(p, rows):
    pairs, history = edges(rows, p)
    periods = {v: order(v, p) for v, _ in pairs}
    assert all(periods[a] == periods[b] for a, b in pairs)
    adj = {v: [] for v in sorted(periods) if periods[v] == p}
    for a, b in pairs:
        if a in adj:
            adj[a].append(b)
    groups = sorted(components(adj), key=lambda g: (len(g), min(g)))
    item = dict(
        p=p,
        pruning=history,
        all_vertices=len(periods),
        vertices=len(adj),
        edges=sum(map(len, adj.values())),
        components=[],
    )
    for g in groups:
        r = sum(y in g for x in g for y in adj[x])
        c = dict(vertices=len(g), edges=r)
        if r == len(g) and p > 1:
            seq = [min(g)]
            for _ in range(len(g) - 1):
                seq.append(next(v for v in adj[seq[-1]] if v in g))
            s = word(seq, p)
            check_word(s, p)
            v = seq[0]
            x = tuple(map(int, s))
            for t in range(1, p + 1):
                v = rotate(v, p)
                x = step(x)
                if v in g:
                    move = seq.index(v)
                    assert x == tuple(map(int, s[move:] + s[:move]))
                    c.update(word=s, relative=t, left_shift=move)
                    break
        elif p in (4, 8):
            c["lengths"] = lengths(g, adj, p)
        item["components"].append(c)
    if p not in (1, 12):
        assert set(adj) == set().union(*groups)
        assert all(y in g for g in groups for x in g for y in adj[x])
    if p == 12:
        assert [len(g) for g in groups] == [60, 60, 60, 168]
        rights = set().union(*groups[:3])
        left = groups[3]
        assert all(len(adj[x]) == 1 for x in rights)
        interior = set(adj) - left - rights
        tails = []
        for i in sorted(left):
            for j in adj[i]:
                if j in left:
                    continue
                path = [i, j]
                while path[-1] not in rights:
                    v = path[-1]
                    assert v in interior and len(adj[v]) == 1
                    interior.remove(v)
                    path.append(adj[v][0])
                assert len(path) == 8
                tails.append(tuple(path))
        assert not interior and len(tails) == 12
        assert all(sum(path[-1] in g for path in tails) == 4 for g in groups[:3])
        assert {tuple(rotate(x, p) for x in path) for path in tails} == set(tails)
        path = tails[0]
        orbit = set()
        for _ in range(p):
            orbit.add(path)
            path = tuple(rotate(x, p) for x in path)
        assert orbit == set(tails) and path == tails[0]
        assert [(c["relative"], c["left_shift"]) for c in item["components"]] == [(3, 45)] * 3 + [
            (1, 70)
        ]
        # A representative with its last left-cycle vertex at site 0.
        x = path[0]
        before = []
        for _ in range(168):
            before.append(x)
            x = next(y for y in adj[x] if y in left)
        x = path[-1]
        after = []
        for _ in range(60):
            after.append(x)
            x = adj[x][0]
        L, M, R = word(before, p), word(path[1:-1], p), word(after, p)
        # Verify the stitch directly. Includes ample full periods on both sides.
        s = L * 3 + L[0] + M + R * 5
        x = tuple(map(int, s))
        y = x
        for t in range(1, 13):
            y = step(y, "G", "A0")[2:-2]
            assert (y == x[2 * t : -2 * t]) == (t == 12)
        item["interface"] = dict(
            left=L,
            centre=L[0] + M,
            right=R,
            convention="...LL centre RR... with centre starting at 0",
            bridges=[[str(x) for x in q] for q in tails],
        )
        # before starts at the last left-cycle vertex, and repeats up to -1.
    # JSON strings preserve packed vertex IDs in JavaScript.
    return item, [(str(a), str(b)) for a in sorted(adj) for b in sorted(adj[a])]
