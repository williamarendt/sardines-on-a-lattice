"""Rebuild the paper's three exact, unlabelled lattice diagrams, using only Python."""

import argparse
import json
import sys
import struct
import zlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from sardines.channel import step, frontier

dark = bytes.fromhex("103947")
pale = bytes.fromhex("E4EFF0")
highlight = bytes.fromhex("C44F2D")
green = bytes.fromhex("008876")
white = bytes([255] * 3)


def png(path, rows):
    width = len(rows[0]) // 3
    assert all(len(r) == 3 * width for r in rows)

    def chunk(k, d):
        return struct.pack(">I", len(d)) + k + d + struct.pack(">I", zlib.crc32(k + d))

    path.write_bytes(
        b"\x89PNG\r\n\x1a\n"
        + chunk(b"IHDR", struct.pack(">2I5B", width, len(rows), 8, 2, 0, 0, 0))
        + chunk(b"IDAT", zlib.compress(b"".join(b"\0" + r for r in rows), 9))
        + chunk(b"IEND", b"")
    )


def lattice(states, mark, scale=15, sy=None):
    rows = []
    sy = sy or scale
    for t, x in enumerate(states):
        cells = [mark(t, j, x) or (dark if c else pale) for j, c in enumerate(x)]
        row = white.join(c * (scale - 1) for c in cells)
        rows.extend([row] * (sy - 1))
        rows.append(white * (len(row) // 3))
    return rows[:-1]


def run(s, steps, b):
    x = tuple(map(int, s))
    a = [x]
    for _ in range(steps):
        x = step(x, "G", b)
        a.append(x)
    return a


def main(dest):
    dest.mkdir(exist_ok=True, parents=True)
    a = "1110011100110011000"
    panels = []
    for b, h in zip(("P", "A0", "ST0", "R0C"), (817, 22, 21, 21)):
        states = run(a, max(h + 1, 26), b)
        if b == "P":
            assert states[0] == states[h] and len(set(states[:h])) == h
        else:
            assert states[h - 1] != states[h] == states[h + 1]
        panels.append(lattice(states[:27], lambda t, j, x: green if t == h and x[j] else None, 22))
    png(dest / "cut.png", [(white * 49).join(lines) for lines in zip(*panels)])
    data = json.loads((HERE / "data" / "graphs.json").read_text())[-1]
    f = data["interface"]
    a, b, c = f["left"], f["centre"], f["right"]
    word = a * 2 + b + c * 3
    x = tuple(map(int, word))
    rows = []
    for t in range(13):
        lo = 2 * len(a) - 84 - 2 * t
        rows.append(x[lo : lo + 175])
        x = step(x, "G", "A0")[2:-2]
    assert rows[0] == rows[-1] and len(set(rows[:-1])) == 12
    png(
        dest / "join.png",
        lattice(
            rows,
            lambda t, j, x: (
                (highlight if x[j] else bytes.fromhex("FDE2CE")) if 84 <= j < 91 else None
            ),
            13,
            22,
        ),
    )
    x = run("0" * 22, 46, "R0C")
    assert x[-1] == x[-2] != x[-3]
    png(
        dest / "wall.png",
        lattice(x[:46], lambda t, j, row: highlight if j + 1 == frontier(row) else None, 32, 16),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=ROOT / "build" / "02" / "figures")
    main(parser.parse_args().out)
