"""Exact finite-graph certificates for F^p(x)=x on the infinite line.

All surviving bi-infinite paths must stay in the graph after deletion of
vertices with no incoming or no outgoing edge. A bad edge is one whose
centre violates F^q(x)=x. If none survive, Fix(F^p) is a subset of Fix(F^q).
The width-25 calculation for p=6 is the largest memory consumer.
"""

import numpy as np


def interior_step(words, width):
    u = words
    v = words >> 1
    w = words >> 2
    z = words >> 3
    s = words >> 4
    return ((~v & ~z) | (z & (w ^ s)) | (u & v & w)) & ((1 << (width - 4)) - 1)


def graph_certificate(p, q=1):
    if not 1 <= q < p <= 6:
        raise ValueError("Use 1 <= q < p <= 6; p=6 is memory intensive.")
    width = 4 * p + 1
    words = np.arange(1 << width, dtype=np.uint32)
    evolved = words.copy()
    for k in range(p):
        evolved = interior_step(evolved, width - 4 * k)
    valid = (evolved & 1) == ((words >> (2 * p)) & 1)
    edges = words[valid]
    del words, evolved, valid
    centre = (edges >> (2 * p)) & 1
    small = (edges >> (2 * (p - q))) & ((1 << (4 * q + 1)) - 1)
    for k in range(q):
        small = interior_step(small, 4 * q + 1 - 4 * k)
    bad = (small & 1) != centre
    del small, centre
    nvertices = 1 << (width - 1)
    vertex_mask = nvertices - 1
    # Bits increase from left to right; the two overlapping windows are low/high.
    source = edges & vertex_mask
    target = edges >> 1
    del edges
    rounds = []
    while True:
        indegree = np.bincount(target, minlength=nvertices)
        outdegree = np.bincount(source, minlength=nvertices)
        active = (indegree > 0) & (outdegree > 0)
        keep = active[source] & active[target]
        rounds.append(
            {
                "edges": len(source),
                "bad_edges": int(bad.sum()),
                "removed_edges": int((~keep).sum()),
            }
        )
        if keep.all():
            break
        source = source[keep]
        target = target[keep]
        bad = bad[keep]
    return {
        "p": p,
        "q": q,
        "window_bits": width,
        "initial_windows": 1 << width,
        "pruning_rounds": rounds,
        "surviving_edges": len(source),
        "surviving_bad_edges": int(bad.sum()),
        "proved_fix_p_subset_fix_q": not bool(bad.any()),
    }


def exclude():
    results = []
    for p, q, expected in [(2, 1, 46), (5, 1, 1429), (6, 3, 4410)]:
        g = graph_certificate(p, q)
        assert g["surviving_edges"] == expected and g["surviving_bad_edges"] == 0
        results.append(g)
    return results
