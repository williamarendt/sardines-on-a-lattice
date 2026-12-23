"""Propagate finite differences exactly relative to a spatially periodic tile."""

from collections import Counter

import numpy as np

from sardines.rule3240 import N8, PHI, Q1


class PeriodicBackground:
    def __init__(self, tile):
        a = np.asarray(tile, dtype=bool)
        self.shape = a.shape
        self.tiles = []
        self.counts = []
        self.incoming = []
        seen = {}
        for t in range(100):
            key = a.tobytes()
            if key in seen:
                if seen[key] != 0:
                    raise ValueError("The background must be periodic from time zero.")
                break
            seen[key] = t
            self.tiles.append(a.copy())
            k = sum(np.roll(a, offset, axis=(0, 1)).astype(np.uint8) for offset in N8)
            incoming = (k == 0).astype(np.int16)
            for n in range(1, 9):
                incoming += np.roll(a & (k == n), PHI[n], axis=(0, 1))
            self.counts.append(k)
            self.incoming.append(incoming)
            a = incoming > 0
        else:
            raise ValueError("Background cycle not found")
        self.period = len(self.tiles)

    def black(self, r, c, t):
        return bool(self.tiles[t % self.period][r % self.shape[0], c % self.shape[1]])

    def step(self, errors, t=0):
        errors = set(errors)
        if not errors:
            return set()
        phase = t % self.period
        h, w = self.shape
        delta_count = Counter()
        affected = set()
        for r, c in errors:
            sign = -1 if self.black(r, c, t) else 1
            for dr, dc in N8:
                delta_count[r + dr, c + dc] += sign
            affected.update((r + dr, c + dc) for dr, dc in Q1)
        changes = Counter()

        def dest(q, b, k):
            if k == 0:
                return q
            if not b:
                return None
            dr, dc = PHI[k]
            return q[0] + dr, q[1] + dc

        for q in affected:
            r, c = q
            b = self.black(r, c, t)
            k = int(self.counts[phase][r % h, c % w])
            before = dest(q, b, k)
            after = dest(q, b ^ (q in errors), k + delta_count[q])
            if before != after:
                if before is not None:
                    changes[before] -= 1
                if after is not None:
                    changes[after] += 1
        result = set()
        for (r, c), delta in changes.items():
            baseline = int(self.incoming[phase][r % h, c % w])
            assert baseline + delta >= 0
            if (baseline + delta > 0) != (baseline > 0):
                result.add((r, c))
        return result

    def canonical(self, errors, t):
        r0 = min(r for r, c in errors)
        c0 = min(c for r, c in errors)
        normalized = frozenset((r - r0, c - c0) for r, c in errors)
        background = np.roll(
            self.tiles[t % self.period], (-r0, -c0), axis=(0, 1)
        ).tobytes()
        return (normalized, background), (r0, c0)

    def explore(self, errors, steps=120, limit=4000):
        errors = set(errors)
        seen = {}
        counts = []
        for t in range(steps + 1):
            counts.append(len(errors))
            if not errors:
                return {"status": "healed", "time": t, "counts": counts}
            key, origin = self.canonical(errors, t)
            if key in seen:
                t0, old = seen[key]
                return {
                    "status": "relative_cycle",
                    "transient": t0,
                    "period": t - t0,
                    "displacement": [origin[0] - old[0], origin[1] - old[1]],
                    "error_size": len(errors),
                    "entry_errors": sorted((r + old[0], c + old[1]) for r, c in key[0]),
                    "counts": counts,
                }
            seen[key] = (t, origin)
            if len(errors) > limit:
                return {
                    "status": "size_limit",
                    "time": t,
                    "error_size": len(errors),
                    "counts": counts,
                }
            if t == steps:
                return {
                    "status": "time_limit",
                    "time": t,
                    "error_size": len(errors),
                    "counts": counts,
                }
            errors = self.step(errors, t)
