"""Exact defect growth. A hole mask uses True for an empty cell."""

import csv

import numpy as np

from sardines.rule3240 import step_holes_array


def first_square(holes, origin, t):
    # Include every site of the causal box, including cropped occupied margins.
    if t < 2:
        return None
    box = np.ones((2 * t + 1, 2 * t + 1), dtype=bool)
    r, c = origin[0] + t, origin[1]
    box[r : r + holes.shape[0], c : c + holes.shape[1]] = ~holes
    horizontal = box[:, :-3] & box[:, 1:-2] & box[:, 2:-1] & box[:, 3:]
    blocks = horizontal[:-3] & horizontal[1:-2] & horizontal[2:-1] & horizontal[3:]
    if blocks.any():
        i, j = np.argwhere(blocks)[0]
        return int(i) - t, int(j)
    return None


def run(path, steps=1024):
    hole = np.ones((1, 1), dtype=bool)
    origin = (0, 0)
    square = None
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(
            [
                "t",
                "white_count",
                "causal_box_area",
                "growth_coefficient_W_over_t2",
                "white_fraction_in_box",
            ]
        )
        for t in range(steps + 1):
            assert origin == (-t, 0) and hole.shape[1] == 2 * t + 1 and hole[0].all()
            assert hole.shape[0] <= 2 * t + 1
            number = int(hole.sum())
            area = (2 * t + 1) ** 2
            writer.writerow(
                [t, number, area, number / t**2 if t else "", number / area]
            )
            if square is None:
                pos = first_square(hole, origin, t)
                if pos:
                    square = [t, *pos]
            if t < steps:
                hole, origin = step_holes_array(hole, origin)
    if steps >= 499:
        assert square == [499, -280, 0]
    if steps == 1024:
        assert number == 2895878
    return {"steps": steps, "holes": number, "first_occupied_4x4_time_row_col": square}
