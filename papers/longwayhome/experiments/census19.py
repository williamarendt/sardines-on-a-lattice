"""No spatial quotient or filtering. Compute all labelled basins on a ring."""
from collections import Counter


def census(n=19):
    mask = (1 << n) - 1
    def left(x):
        return (x >> 1) | ((x & 1) << (n - 1))
    def right(x):
        return ((x << 1) & mask) | (x >> (n - 1))
    def step(x):
        a, b = left(x), right(x)
        return (mask ^ (a | b)) | left(x & (a ^ b)) | right(x & a & b)

    cycle = Counter()
    basin = Counter()
    label = [0] * (1 << n)
    for x in range(1 << n):
        if label[x]:
            continue
        y, path = x, []
        while not label[y]:
            path.append(y)
            label[y] = -len(path)
            y = step(y)
        p = label[y]
        if p < 0:
            p = len(path) + p + 1
            cycle[p] += 1
        basin[p] += len(path)
        for z in path:
            label[z] = p
    assert sum(basin.values()) == 1 << n
    return [(p, cycle[p], p*cycle[p], basin[p]) for p in sorted(cycle)]


if __name__ == '__main__':
    print('period cycles recurrent_words basin_words')
    for row in census():
        print(*row)
