"""SCA1[1;LN;E1;E1;B;C2;1]: count 1 moves left, count 2 right.

Bits are 1=black, 0=white. Spatial words are written left to right;
an integer uses bit j for site j (LSB is the leftmost displayed site).
"""

from itertools import product
from math import comb

RULE_ID = "SCA1[1;LN;E1;E1;B;C2;1]"


def local(u, v, w, z, s):
    return int((not v and not z) or (z and (w ^ s)) or (u and v and w))


def local_constant_left(u, v, w, z, s):
    return int((not v and not z) or (z and (w or s)))


def step(word):
    n = len(word)
    if n < 3:
        raise ValueError("The two neighbouring sites must be distinct: use n >= 3.")
    return tuple(local(*(word[(j + k) % n] for k in range(-2, 3))) for j in range(n))


def step_particles(word, phi=(0, -1, 1)):
    n = len(word)
    if n < 3:
        raise ValueError("Use n >= 3.")
    out = [0] * n
    for j, b in enumerate(word):
        count = int(word[(j - 1) % n]) + int(word[(j + 1) % n])
        if b:
            out[(j + phi[count]) % n] = 1
        elif count == 0:
            out[j] = 1
    return tuple(out)


def integer_word(x, n):
    return tuple((x >> j) & 1 for j in range(n))


def word_integer(word):
    return sum(b << j for j, b in enumerate(word))


def vector_step(a, n):
    mask = (1 << n) - 1
    u = ((a << 2) | (a >> (n - 2))) & mask
    v = ((a << 1) | (a >> (n - 1))) & mask
    z = ((a >> 1) | (a << (n - 1))) & mask
    s = ((a >> 2) | (a << (n - 2))) & mask
    return ((~v & ~z) | (z & (a ^ s)) | (u & v & a)) & mask


def fixed_language(word):
    n = len(word)
    return all(
        tuple(word[(j + k) % n] for k in range(3)) not in ((0, 0, 0), (0, 1, 1))
        for j in range(n)
    )


def fixed_count_by_weight(n, k):
    if k == n:
        return 1
    if k <= 0 or not 0 <= n - 2 * k <= k:
        return 0
    return n * comb(k, n - 2 * k) // k


def fibonacci(n):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def lucas(m):
    if m < 2:
        raise ValueError("Use m >= 2.")
    return fibonacci(m - 1) + fibonacci(m + 1)


def fixed_basin_size(word):
    """Exact full basin size for a fixed point on a ring, including itself."""
    assert fixed_language(word)
    n = len(word)
    if all(word):
        return 2
    black = [j for j, b in enumerate(word) if b]
    eligible = [bool(word[(j - 2) % n] and word[(j + 2) % n]) for j in black]
    if all(eligible):
        return lucas(len(black))
    cut = eligible.index(False)
    result = 1
    run = 0
    for k in range(1, len(black) + 1):
        if eligible[(cut + k) % len(black)]:
            run += 1
        else:
            result *= fibonacci(run + 2)
            run = 0
    return result


def cyclic_forbidden(word, pattern):
    n = len(word)
    return sum(
        tuple(word[(j + k) % n] for k in range(len(pattern))) == tuple(pattern)
        for j in range(n)
    )


def seed_to_holes(black):
    black = set(black)
    arrivals = {
        j + (0, -1, 1)[int(j - 1 in black) + int(j + 1 in black)] for j in black
    }
    covered = {j + d for j in black for d in (-1, 0, 1)}
    return covered - arrivals


def holes_step(holes):
    holes = set(holes)
    return {
        j
        for j in {i + d for i in holes for d in range(-2, 3)}
        if not local(*(int(j + d not in holes) for d in range(-2, 3)))
    }


def primitive_period(word):
    n = len(word)
    return next(
        p
        for p in range(1, n + 1)
        if n % p == 0 and all(word[j] == word[j % p] for j in range(n))
    )


def orbit(word, p):
    result = [tuple(word)]
    for _ in range(p):
        result.append(step(result[-1]))
    return result


def long_period_word(n):
    if n not in (7, 10, 11) and n < 13:
        raise ValueError("This construction covers 7, 10, 11 and every n >= 13.")
    for b in range(1, n // 4 + 1):
        if n - 4 * b >= 3 and (n - 4 * b) % 3 == 0:
            a = (n - 4 * b) // 3
            return tuple([1, 1, 0] * a + [1, 1, 0, 0] * b)
    raise AssertionError("Positive combination of 3 and 4 missing.")


def rule_integer():
    return sum(local(*bits) << j for j, bits in enumerate(product((0, 1), repeat=5)))
