"""Paper II. Left-to-right tuples of bits. G=(left,right), U=(left,left)."""


def step(word, rule="G", boundary="P"):
    """Direct source update on a ring or an interval with empty exterior."""
    n = len(word)
    if rule not in ("G", "U") or boundary not in ("P", "A0", "ST0", "R0C"):
        raise ValueError("unknown table or boundary")
    ring = boundary == "P"
    if n < 2 + ring or not all(b in (0, 1) for b in word):
        raise ValueError("need binary cells, n>=3 on rings and n>=2 on intervals")
    result = [0] * n
    for i, b in enumerate(word):
        k = (int(word[i - 1]) if i or ring else 0) + (
            int(word[(i + 1) % n]) if ring or i + 1 < n else 0
        )
        if not k:
            result[i] = 1
        elif b:
            j = i + (1 if rule == "G" and k == 2 else -1)
            if not (0 <= j < n):
                if ring:
                    j %= n
                elif boundary == "A0":
                    continue
                elif boundary == "ST0":
                    j = i
                else:
                    j = 2 * i - j
            result[j] = 1
    return tuple(result)


def frontier(word):
    """One-based right endpoint of the last adjacent pair, or zero."""
    return max((j + 1 for j in range(1, len(word)) if word[j - 1] and word[j]), default=0)


def fixed_interval(word, rule, boundary):
    """Structural test from the paper. The right wall is never used."""
    if boundary not in ("A0", "ST0", "R0C") or rule not in ("G", "U") or len(word) < 2:
        raise ValueError("invalid interval")
    j = frontier(word)
    if j and not (
        j == 2 and boundary == "R0C" or j == 3 and rule == "G" and boundary == "ST0" and word[0]
    ):
        return False
    return "000" not in "0" + "".join(map(str, word)) + "0"


def vector_step(x, n, rule, boundary):
    """Packed scalar or NumPy vector. Bit zero is the leftmost site."""
    mask = (1 << n) - 1
    l = (x << 1) & mask
    r = x >> 1
    if boundary == "P":
        l |= x >> (n - 1)
        r |= (x & 1) << (n - 1)
    go_l = x & ((l ^ r) if rule == "G" else (l | r))
    go_r = (x & l & r) if rule == "G" else 0
    y = (~(l | r) | (go_l >> 1) | (go_r << 1)) & mask
    if boundary == "P":
        y |= ((go_l & 1) << (n - 1)) | (go_r >> (n - 1))
    elif boundary == "R0C":
        y |= (go_l & 1) << 1
    elif boundary == "ST0":
        y |= go_l & 1
    return y


def advance_patch(word, t, rule="G", background=1):
    """Exact t-tick state on the given window of an initially uniform exterior."""
    if t < 0 or background not in (0, 1):
        raise ValueError()
    x = (background,) * (2 * t) + tuple(word) + (background,) * (2 * t)
    for _ in range(t):
        x = step(x, rule, "A0")[2:-2]
    return x
