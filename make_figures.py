"""Render discrete states directly to RGB PNGs. All cells are exact."""

import struct
import zlib
from pathlib import Path

import numpy as np

from sardines.line import holes_step
from sardines.rule3240 import step_holes_array

OCCUPIED = [12, 55, 72]
EMPTY = [237, 246, 243]
FRONT = [220, 91, 54]
OUT = Path(__file__).resolve().parent / "figures"


def chunk(kind, data):
    return (
        struct.pack(">I", len(data))
        + kind
        + data
        + struct.pack(">I", zlib.crc32(kind + data))
    )


def png(name, pixels):
    h, w, _ = pixels.shape
    header = struct.pack(">IIBBBBB", w, h, 8, 2, 0, 0, 0)
    rows = b"".join(b"\0" + row.tobytes() for row in pixels)
    data = (
        b"\x89PNG\r\n\x1a\n"
        + chunk(b"IHDR", header)
        + chunk(b"IDAT", zlib.compress(rows, 9))
        + chunk(b"IEND", b"")
    )
    (OUT / name).write_bytes(data)


def draw():
    OUT.mkdir(exist_ok=True)
    mask = np.ones((1, 1), bool)
    origin = (0, 0)
    scale = {8: 30, 32: 8, 128: 2}
    for t in range(129):
        if t in scale:
            assert origin == (-t, 0)
            cells = np.full((2 * t + 1, 2 * t + 1, 3), OCCUPIED, dtype=np.uint8)
            cells[: mask.shape[0], : mask.shape[1]][mask] = EMPTY
            cells[0] = FRONT
            size = scale[t]
            png(f"hole-{t}.png", cells.repeat(size, 0).repeat(size, 1))
        if t < 128:
            mask, origin = step_holes_array(mask, origin)
    # Each row represents a time. Show columns -3 through 31, inclusive.
    cells = np.full((15, 35, 3), OCCUPIED, dtype=np.uint8)
    holes = {0}
    for t in range(15):
        for j in holes:
            cells[t, j + 3] = FRONT if j == max(holes) else EMPTY
        holes = holes_step(holes)
    raster = cells.repeat(30, 0).repeat(30, 1)
    raster[29::30] = [142, 173, 177]
    raster[:, 29::30] = [142, 173, 177]
    png("column-wave.png", raster)


if __name__ == "__main__":
    draw()
