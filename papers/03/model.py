"""Exact finite defects. Only the Python standard library is used."""
from collections import Counter
from itertools import permutations
from pathlib import Path

HERE = Path(__file__).resolve().parent
D = ((-1,0), (-1,1), (0,1), (1,1), (1,0), (1,-1), (0,-1), (-1,-1))
Q = D + ((0,0),)


def inverse_words():
    for word in permutations("12345678"):
        if word[0] == min(word[::2]) and word[1] < word[-1]:
            yield "".join(word)


def forward(word):
    return "".join(str(1 + word.index(k)) for k in "12345678")


def step(holes, table):
    """All arrays and sets use the frame moving with port phi(8)."""
    directions = [(0,0)] + [D[int(k)-1] for k in table]
    u,v = directions[8]
    counts = Counter((r+i,c+j) for r,c in holes for i,j in Q)
    new = set(counts)
    births = 0
    for (r,c), n in counts.items():
        empty = (r,c) in holes
        k = 8 - n + empty
        if k and empty:
            continue
        births += empty
        i,j = directions[k]
        new.discard((r+i-u,c+j-v))
    return new, births


def movie(table, ticks, initial=((0,0),)):
    holes = set(initial)
    yield holes
    for _ in range(ticks):
        holes,_ = step(holes, table)
        yield holes


def read_counts():
    data = {}
    lines = (HERE/"data"/"counts.txt").read_text().splitlines()
    for i, (word, line) in enumerate(zip(inverse_words(), lines, strict=True), 1):
        name, *seq = line.split()
        assert name == word and len(seq) == 100
        data[i] = (word,(1,*map(int,seq)))
    assert len(data) == 5040 and data[3240][0] == "21876543"
    return data
