"""Autonomous finite cores with left boundary 11 and right boundary 01."""

import numpy as np

from sardines.line import holes_step as hole_step


def core_graph(n):
    mask = (1 << n) - 1
    words = np.arange(1 << n, dtype=np.uint32)
    u = ((words << 2) | 3) & mask
    v = ((words << 1) | 1) & mask
    z = words >> 1
    s = (words >> 2) | (1 << (n - 1))
    succ = ((~v & ~z) | (z & (words ^ s)) | (u & v & words)) & mask
    diff = words ^ succ
    first = diff & (~diff + np.uint32(1))
    assert np.all((words & first) == 0) and np.all((succ & first) == first)
    indegree = np.bincount(succ, minlength=1 << n).astype(np.int32)
    queue = [int(x) for x in np.nonzero(indegree == 0)[0]]
    j = 0
    while j < len(queue):
        x = queue[j]
        j += 1
        y = int(succ[x])
        indegree[y] -= 1
        if indegree[y] == 0:
            queue.append(y)
    recurrent = np.nonzero(indegree > 0)[0]
    remaining = set(map(int, recurrent))
    hist = {}
    witness = []
    while remaining:
        start = min(remaining)
        cycle = []
        x = start
        while True:
            remaining.remove(x)
            cycle.append(x)
            x = int(succ[x])
            if x == start:
                break
        hist[len(cycle)] = hist.get(len(cycle), 0) + 1
        if len(cycle) > len(witness):
            witness = cycle
    dist = np.zeros(1 << n, dtype=np.uint32)
    for x in reversed(queue):
        dist[x] = dist[succ[x]] + 1
    return {
        "width": n,
        "states": 1 << n,
        "maximum_transient": int(dist.max()),
        "maximum_transient_witness_lsb_is_leftmost": int(dist.argmax()),
        "cycle_histogram": hist,
        "longest_cycle": witness[:100],
        "lex_monotonicity_verified": True,
    }


def run():
    checks = 0
    for n in range(1, 11):
        for mask in range(1, 1 << n):
            holes = {i for i in range(n) if mask >> i & 1}
            lo, hi = min(holes), max(holes)
            for t in range(1, 15):
                holes = hole_step(holes)
                tail = {hi + 2 * j + 1 for j in range(t)} | {hi + 2 * t}
                assert {i for i in holes if i > hi} == tail
                assert min(holes) >= lo
                checks += 1
    assert checks == 28504
    results = []
    fixed_counts = [1, 2, 3]
    for n in range(1, 20 + 1):
        while len(fixed_counts) <= n:
            k = len(fixed_counts)
            fixed_counts.append(fixed_counts[k - 2] + fixed_counts[k - 3] + 2)
        r = core_graph(n)
        assert r["cycle_histogram"] == {1: fixed_counts[n]}
        results.append(r)
    return {"checks": checks, "graphs": results}
