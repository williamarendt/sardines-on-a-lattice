"""Fast regression tests independent of the large experimental tables."""

import itertools
import unittest

import numpy as np

from sardines import catalogue as cat
from sardines import finite, line
from sardines import rule3240 as rule
from sardines.cycles import find_cycle
from sardines.defects import PeriodicBackground


class Catalogue(unittest.TestCase):
    def test_families(self):
        for name, size in zip(
            cat.SMALL, (1, 12, 2, 3, 5040, 1, 5, 60, 15), strict=True
        ):
            self.assertEqual(len(cat.representatives(name)), size)
            self.assertEqual(cat.class_count(name), size)
        self.assertEqual(
            [len(cat.orbit("TR3I", w)) for w in cat.representatives("TR3I")],
            [6, 6, 6, 12, 6],
        )
        for name in ("CU18", "CU26"):
            n = cat.FAMILIES[name][1]
            self.assertEqual(len(cat.orbit(name, range(1, n + 1))), 48)

    def test_all_sq8(self):
        raw = set()
        for w in cat.representatives("SQ8"):
            part = cat.orbit("SQ8", w)
            self.assertEqual(min(part), w)
            self.assertEqual(len(part), 8)
            raw.update(part)
        self.assertEqual(len(raw), 40320)
        self.assertEqual(cat.identify("SQ8", (2, 3, 4, 5, 6, 7, 8, 1)), 3240)
        self.assertEqual(
            tuple(cat.MOORE[i] for i in cat.forward(cat.representative("SQ8", 3240))),
            rule.PHI[1:],
        )

    def test_validation(self):
        for rank in (0, 5041):
            with self.assertRaises(ValueError):
                cat.representative("SQ8", rank)
        with self.assertRaises(ValueError):
            cat.identify("SQ4", (1, 2, 2, 4))


class Dynamics(unittest.TestCase):
    def test_shapes(self):
        for name, shape in [
            ("LN4", (12,)),
            ("LN2F", (7,)),
            ("SQ4", (8, 7)),
            ("HX6", (6, 6)),
            ("CU6", (5, 6, 7)),
            ("TR3I", (6, 7, 2)),
            ("TR3P", (6, 7, 2)),
        ]:
            for value in (0, 1):
                self.assertTrue(finite.step(np.full(shape, value), name, 1).all())
        a = np.random.default_rng(10).integers(2, size=(7, 8, 2))
        self.assertTrue(
            np.array_equal(finite.step(a, "TR3I", 1), finite.step(a, "TR3P", 1))
        )

    def test_boundaries(self):
        for boundary, expected in [
            ("A0", [1, 0, 0]),
            ("ST0", [1, 0, 0]),
            ("R0C", [1, 1, 0]),
            ("P", [1, 0, 1]),
        ]:
            self.assertEqual(
                finite.step([1, 1, 0], "LN2", 1, boundary).tolist(), expected
            )
        self.assertEqual(
            finite.step([1, 1, 1, 0], "LN2", 1, "A0").tolist(), [0, 1, 1, 0]
        )
        self.assertEqual(
            finite.step([1, 1, 1, 0], "LN2", 1, "ST0").tolist(), [1, 1, 1, 0]
        )
        with self.assertRaises(ValueError):
            finite.step(np.zeros((4, 4)), "HX6", 1, "R0C")

    def test_column_reduction(self):
        for x in itertools.product((0, 1), repeat=5):
            a = np.tile(x, (5, 1))
            self.assertEqual(tuple(finite.step(a)[2]), line.step(x))
            self.assertEqual(tuple(rule.step_torus(a)[2]), line.step_particles(x))
            self.assertEqual(tuple(finite.step(x, "LN2", 1)), line.step(x))

    def test_torus(self):
        a = np.random.default_rng(13).random((7, 9)) < 0.41
        self.assertTrue(np.array_equal(rule.step_torus(a), finite.step(a)))
        self.assertEqual(find_cycle(a, max_evaluations=1)[0]["status"], "unknown")
        for x, period in [("1101100", 7), ("111111", 1), ("11101110", 4)]:
            report, _ = find_cycle(
                np.tile(list(map(int, x)), (5, 1)), max_evaluations=128
            )
            self.assertEqual(report["minimal_period_p"], period)

    def test_integer_hole_masks(self):
        holes = {(-2, 3), (-1, 4)}
        mask, origin = rule.holes_to_array(holes)
        expected = rule.step_holes_set(holes)
        for dtype in (np.uint8, np.int64):
            with self.subTest(dtype=dtype):
                result = rule.step_holes_array(mask.astype(dtype), origin)
                self.assertEqual(rule.array_to_holes(*result), expected)

    def test_plane(self):
        h = {(0, 0)}
        for t, n in enumerate([1, 4, 13, 26, 45, 70]):
            self.assertEqual(len(h), n)
            self.assertEqual(rule.top_front(h)[:2], (-t, set(range(2 * t + 1))))
            h = rule.step_holes_set(h)
        self.assertEqual(
            rule.seed_details(rule.SEED_A)[2], rule.seed_details(rule.SEED_B)[2]
        )
        bg = PeriodicBackground([[1, 0], [0, 0]])
        self.assertEqual(bg.step({(0, 0)}), set())
        self.assertEqual(bg.step({(0, 0), (0, 2)}), {(0, 1)})


if __name__ == "__main__":
    unittest.main()
