"""Paper II regression tests. Run with unittest discovery at the repository root."""

from collections import Counter
from itertools import product
import json
from math import prod
from pathlib import Path
import unittest

from sardines.channel import advance_patch, fixed_interval, frontier, step, vector_step


def fib(n):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def basin_size(x):
    """Predecessors of a ring fixed word, including the fixed word."""
    if all(x):
        return 2
    n = len(x)
    marks = [bool(x[(j - 2) % n] and x[(j + 2) % n]) for j, b in enumerate(x) if b]
    m = len(marks)
    if all(marks):
        return fib(m - 1) + fib(m + 1)
    k = marks.index(False)
    runs = "".join(str(int(b)) for b in marks[k:] + marks[:k]).split("0")
    return prod(fib(len(a) + 2) for a in runs)


def cycle(s, rule, wall):
    seen = {}
    while s not in seen:
        seen[s] = len(seen)
        s = step(s, rule, wall)
    return seen[s], len(seen) - seen[s]


class Channel(unittest.TestCase):
    def test_cut(self):
        x = tuple(map(int, "1110011100110011000"))
        for b, answer in zip(("P", "A0", "ST0", "R0C"), ((0, 817), (22, 1), (21, 1), (21, 1))):
            self.assertEqual(cycle(x, "G", b), answer)
        y = x
        for _ in range(43):
            y = step(y)
        self.assertEqual(y, x[-12:] + x[:-12])

    def test_compatibility(self):
        # The previous file is available after merging into the series repo.
        try:
            from sardines import line
        except ImportError:
            self.skipTest("Paper I is absent in this standalone folder")
        for n in range(3, 10):
            for x in product((0, 1), repeat=n):
                self.assertEqual(step(x), line.step(x))
                self.assertEqual(step(x, "U"), line.step_particles(x, (0, -1, -1)))

    def test_fixed_basins(self):
        for n in range(3, 12):
            words = list(product((0, 1), repeat=n))
            to = [{x: step(x, r) for x in words} for r in ("G", "U")]
            basins = []
            for f in to:
                targets = {x: y for x, y in f.items() if y == f[y]}
                self.assertTrue(all((x in targets) == (y in targets) for x, y in f.items()))
                for x, c in Counter(targets.values()).items():
                    self.assertEqual(c, basin_size(x))
                basins.append(targets)
            self.assertEqual(*basins)

    def test_intervals(self):
        for n in range(2, 10):
            for x in product((0, 1), repeat=n):
                packed = sum(v << i for i, v in enumerate(x))
                for r in ("G", "U"):
                    for b in ("A0", "ST0", "R0C"):
                        y = step(x, r, b)
                        self.assertEqual(fixed_interval(x, r, b), x == y)
                        self.assertEqual(
                            vector_step(packed, n, r, b), sum(v << i for i, v in enumerate(y))
                        )
                        self.assertNotIn("0000", "0" + "".join(map(str, y)) + "0")
                        j = frontier(y)
                        k = frontier(step(y, r, b))
                        self.assertLessEqual(k, j)
                        if j >= 3:
                            self.assertIn(k, (j - 1, j) if r == "G" else (j - 1,))
        self.assertEqual(cycle((0,) * 16, "G", "R0C"), (35, 1))
        self.assertEqual(cycle((0,) * 22, "G", "R0C"), (45, 1))

    def test_infinite_window(self):
        for r in ("G", "U"):
            for b in (0, 1):
                x = (1, 1, 0, 1, 0, 0, 1)
                y = (b,) * 26 + x + (b,) * 26
                for t in range(13):
                    self.assertEqual(advance_patch(x, t, r, b), y[26:-26])
                    y = step(y, r, "P")

    def test_interface(self):
        path = Path(__file__).resolve().parents[1] / "papers" / "02" / "data" / "graphs.json"
        a = json.loads(path.read_text())[-1]["interface"]
        L, M, R = a["left"], a["centre"], a["right"]
        self.assertEqual((len(L), len(M), len(R)), (168, 7, 60))
        for tail in (L, R):
            self.assertEqual(cycle(tuple(map(int, tail)), "G", "P"), (0, 12))
        x = tuple(map(int, L * 3 + M + R * 5))
        y = x
        for t in range(1, 13):
            y = step(y, "G", "A0")[2:-2]
            self.assertEqual(x[2 * t : -2 * t] == y, t == 12)
        framed = tuple(map(int, L[-84:] + M + (R + R)[:84]))
        self.assertEqual(cycle(framed, "G", "P"), (841, 770))

    def test_invalid(self):
        for x in ((0,), (1, 1), (0, 8, 0)):
            with self.assertRaises(ValueError):
                step(x)


if __name__ == "__main__":
    unittest.main()
