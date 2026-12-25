"""Independent checks for The Long Way Home. Only the Python standard library."""
from collections import Counter, defaultdict
from itertools import product
from math import gcd
from pathlib import Path
import sys

from census19 import census

ROOT = Path(__file__).resolve().parents[1]/'data'
C, D, S = '110', '1100', '101'
A, B = C + D, C + D + D
H, V = A + C + A, '111001010110'
tiles = dict(A=A, B=B, H=H)
heads = dict(A=S+C, B=S+C+D, H=S+C+C+A)
mark, event = S+C, S+C+C+C+'1'


def rot(x, d):
    d %= len(x)
    return x[d:] + x[:d]


def primitive(x):
    return all(rot(x, i) != x for i in range(1, len(x)))


def X(w):
    return heads[w[0]] + ''.join(tiles[z] for z in w[1:])


def make(gaps):
    return X('H' + 'B'.join('A' * j for j in gaps))


def prediction(gaps):
    b, s = len(gaps)-1, sum(gaps)
    assert b >= 1 and primitive(gaps)
    n = 16 + 11*b + 7*s
    k = (b+1)*(b+s+4) + s
    q, d = 5*k + 4*b*(b+1), (-2*k) % n
    return n, q, d, n*q//gcd(n, d)


def f(y):
    # One step of F = sigma^(-1) G in a window, with fixed outer bits.
    a = '100' + y + '1'
    return ''.join('1' if ((v == z == '0') or (z == '1' and w != h)
                           or (u == v == w == '1')) else '0'
                   for u, v, w, z, h in zip(a, a[1:], a[2:], a[3:], a[4:]))


def step(x):
    # Independent definition using sends, simultaneous births and mergers.
    n = len(x)
    out = ['0']*n
    for i, cell in enumerate(x):
        k = int(x[i-1]) + int(x[(i+1) % n])
        if k == 0:
            out[i] = '1'
        elif cell == '1':
            out[(i + (1 if k == 2 else -1)) % n] = '1'
    return ''.join(out)


def localchecks():
    cases = [
        ('A', heads['A']+A, 5, A+S+C),
        ('B', heads['B']+A, 9, B+S+C),
        ('zero', heads['H']+B+A, 20, B+H+S+C),
        ('start', heads['H']+A+A, 15, B+A+V),
        ('repeat', V+A, 5, A+V),
        ('finish', V+D+A, 10, H+S+C),
    ]
    traces = []
    for name, source, ticks, target in cases:
        y = source
        seen = []
        for i in range(ticks+1):
            assert y.endswith('0')
            traces.append(f'{name} {i:2d} {y}')
            if 0 < i < ticks:
                if mark in y:
                    seen.append(i)
                if name in ('A', 'B'):
                    assert mark not in y
                # Any marker lying inside Y has enough trailing bits
                # to decide that it does not start the event signature.
                for j in range(len(y)):
                    if y.startswith(mark, j):
                        assert len(y)-j >= len(event)
                        assert not y.startswith(event, j)
            if i != ticks:
                assert f(y) == rot(step(D+y+D), -1)[len(D):-len(D)]
                y = f(y)
        assert seen == {'A': [], 'B': [], 'zero': [6,8,11], 'start': [6,8,11],
                        'repeat': [1,3], 'finish': [1,3]}[name]
        assert y == target
    assert mark not in D+V+D
    # The two short rings with no fixed exterior for the zero-gap step.
    for w in ('', 'A'):
        x = X('HB'+w)
        for i in range(1, 21):
            x = rot(step(x), -1)
            if i < 20:
                assert event not in x+x
        assert x == rot(X(w+'BH'), -28)
    return '\n'.join(traces)+'\n'


def first(x, bound):
    # Implements a send from the source cells, unlike the incoming-site
    # vector formula of rings.cpp. Low bit is site zero.
    n = len(x)
    mask = (1 << n)-1
    state = int(x[::-1], 2)
    translations = {}
    for d in range(n):
        key = (state >> d) | ((state << (n-d)) & mask)
        translations.setdefault(key, d)
    w = len(translations)
    for q in range(1, bound+1):
        a = (state >> 1) | ((state & 1) << (n-1))
        b = ((state << 1) & mask) | (state >> (n-1))
        left, right = state & (a ^ b), state & a & b
        state = ((mask ^ (a | b)) | (left >> 1) | ((left & 1) << (n-1))
                 | ((right << 1) & mask) | (right >> (n-1)))
        if state in translations:
            d = translations[state]
            return w, q, d, q*w//gcd(w, d)
    raise AssertionError((n, x, bound))


def period(values):
    return next(i for i in range(1, len(values)+1)
                if len(values) % i == 0 and values == rot(values, i))


def mk(distances, gaps):
    """Make the tile word from the two lists."""
    m = sum(distances)-1
    assert m == len(gaps) and min(distances) >= 2 and len(distances) < m
    slots = ['B']*m
    j = 0
    for distance in distances:
        slots[j] = 'H'
        j += distance
    return ''.join(a+'A'*b for a, b in zip(slots, gaps))


def parameters(m, h, s, eta):
    """Return size, first shape return, left shift and labelled period."""
    n = 11*m + 6*h + 7*s - 1
    K = m*(m+2*h+s+1) + s
    T = m*(9*m+2*h+5*s+9) + 5*s
    assert T % eta == K % eta == 0
    q, k = T//eta, K//eta
    d = (-2*k) % n
    return n, q, d, q*n//gcd(n, d)


def theo(distances, gaps):
    h, m = len(distances), len(gaps)
    eta = (h//period(distances))*(m//period(gaps))
    return parameters(m, h, sum(gaps), eta)


def comp(total, n):
    """All weak compositions of total into n parts."""
    if n == 1:
        yield (total,)
        return
    for a in range(total+1):
        for z in comp(total-a, n-1):
            yield (a,)+z


def tile_records(limit):
    """Maximize the period at each circumference through limit in the tile family."""
    best = {}
    for m in range(2, (limit-5)//11+1):
        for h in range(1, (m+1)//2+1):
            base = 11*m + 6*h - 1
            for s in range((limit-base)//7+1):
                n = base + 7*s
                eta = (h if m+1 == 2*h else 1)*(m if not s else 1)
                _, q, d, p = parameters(m, h, s, eta)
                K = m*(m+2*h+s+1) + s
                T = m*(9*m+2*h+5*s+9) + 5*s
                D = 96*h*h + 136*h*s + 28*s*s + 56*h - 41*s - 12
                assert 121*K == n*n + (10*h-3*s+13)*n - D
                J = 9*n*n-40*n-211
                if s:
                    u, v = h-1, s-1
                    z = 6*u+7*v
                    assert 2 <= D <= 128*(h+s)**2
                    assert J-121*T == 11*m*(86*u+71*v) + 9*z*z + 1056*u+627*v
                    assert J-121*T >= 40*n*(u+v)
                else:
                    assert q <= n+4 and (n+4)*121 < J
                assert 121*gcd(n, 2)*p <= n*J
                if n not in best or p > best[n][0]:
                    best[n] = (p, q, d, m, h, s)
    return best


def second_order():
    best = tile_records(2630)
    for n in range(27, 2631):
        p = best.get(n, (0,))[0]
        equality = 121*gcd(n, 2)*p == n*(9*n*n-40*n-211)
        assert equality == (n % 11 == 1 and n % 263 != 0)
    assert [int(n) for n, _, _, p, *_ in rows('maxima.txt')
            if best.get(int(n), (0,))[0] == int(p)] == [27, 34, 41, 45]
    assert best[2630][:2] == (664430050, 505270)
    assert best[2630][3:] == (235, 3, 4)
    examples = [
        ((3,), (0, 0), (27, 29, 17, 783)),
        ((2, 4), (1, 0, 0, 0, 0), (73, 320, 34, 23360)),
        ((3, 3), (1, 0, 0, 0, 0), (73, 160, 17, 11680)),
        ((239,), (1,)+(0,)*237, (2630, 513609, (-2*57597) % 2630, 2568045)),
        ((232, 2, 2), (4,)+(0,)*234, (2630, 505270, (-2*57814) % 2630, 664430050)),
    ]
    for distances, gaps, record in examples:
        assert theo(distances, gaps) == record
        assert first(X(mk(distances, gaps)), record[1]) == record
    print('Sharp tile bound through 2630 and the first exceptional multiple of 263 verified.')


def allclocks():
    # One rotation representative per list. The lists may be imprimitive.
    counts = []
    for L in range(2, 13):
        count = 0
        for h in range(1, (L+1)//2+1):
            for d in comp(L+1-2*h, h):
                if d != min(rot(d,i) for i in range(h)):
                    continue
                D = tuple(i+2 for i in d)
                for s in range(5):
                    for c in comp(s,L):
                        if c != min(rot(c,i) for i in range(L)):
                            continue
                        x = X(mk(D,c))
                        predicted = theo(D,c)
                        assert first(x,predicted[1]) == predicted
                        count += 1
        counts.append(count)
    assert counts == [9,26,40,104,152,336,585,1134,1854,3750,6240]
    print(sum(counts), 'two-list examples verified by direct evolution.')


def upper():
    # Work in unbounded integers for all power comparisons.
    for n, r, p in rows('small.txt'):
        n, r, p = map(int, (n,r,p))
        assert (p**5 <= 10**n) and ((p**5 == 10**n)==(n==5))
        if n>=6:
            assert 100**n*r**5 < 999**n
            assert 100**n*r**5 * 999**9 <= 100**9*61**5 * 999**n
            if n == 9:
                assert r == 61
        assert r==sum(int(d)*int(k) for a,d,k,_ in rows('basins.txt') if int(a)==n)
        assert p==max(int(d) for a,d,k,_ in rows('basins.txt') if int(a)==n)
    T = {int(i):int(t) for name,i,t,*rest in (r for r in rows('bound.txt') if len(r)>=3) if name=='trace'}
    assert set(T) == set(range(1, 86))
    for n in range(25,86):
        assert 100*(T[n]+4)**5 * 100**n < 97*999**n
    print('Integer trace inequalities verified. Rebuild the matrix with bound.cpp.')


def checkfamilies():
    count = 0
    for length in range(2, 9):
        for gaps in product(range(3 if length <= 6 else 2), repeat=length):
            if not primitive(gaps):
                continue
            x = make(gaps)
            n, q, d, p = prediction(gaps)
            assert first(x, q) == (n, q, d, p)
            count += 1
    for gaps in [(50, 0), (0, 13, 1), (9, 0, 4, 7), (1,)+(0,)*50]:
        n, q, d, p = prediction(gaps)
        assert first(make(gaps), q) == (n, q, d, p)
        count += 1
    assert prediction((1,)+(0,)*100) == (1123, 93430, 125, 104921890)
    assert first(make((1,)+(0,)*100), 93430) == (1123, 93430, 125, 104921890)
    print(f'{count} primitive gap lists and the 1123-cell example checked by direct evolution.')


def rows(file):
    for line in (ROOT/file).read_text().splitlines():
        yield line.split()


def censuschecks():
    direct = census()
    assert direct == [tuple(map(int, r)) for r in list(rows('labelled19.txt'))[1:]]
    assert first('1110011100110011000', 43) == (19, 43, 7, 817)
    assert first('10101001111001101100110011000', 147) == (29, 147, 8, 4263)
    totals, cycles = Counter(), {}
    for n, p, a, b in rows('basins.txt'):
        n, p, a, b = map(int, (n, p, a, b))
        if (n, p) == (29, 4263):
            assert (a, b) == (1, 256545890)
        totals[n] += b
        cycles[n, p] = a
        if n == 19:
            assert (p, a, p*a, b) in direct
    assert all(totals[n] == 2**n for n in range(3, 30))
    print('Labelled 19-ring census and basin totals verified.')
    primitive_cycles = defaultdict(list)
    num = 0
    for n, q, d, p, h, x in rows('primitive.txt'):
        n, q, d, p, h = map(int, (n, q, d, p, h))
        assert len(x) == n and first(x, q) == (n, q, d, p)
        assert h == gcd(n, d)
        primitive_cycles[n].append((p, q, h))
        num += 1
    print(f'{num} primitive-space representatives verified.')
    baseline = {int(r[0]): tuple(map(int, r[2:5])) for r in rows('unfiltered.txt')}
    sizes = []
    for n, candidates, count, p, q, d, maxq, x in rows('maxima.txt'):
        n, count, p, q, d, maxq = map(int, (n, count, p, q, d, maxq))
        sizes.append(n)
        assert len(x) == n and first(x, q)[1:] == (q, d, p)
        # Proper spatial subperiods are obtained by repetition. The full
        # word is the unique temporal cycle of spatial period one.
        allrows = [(1, 1, 1)]
        if n % 2 == 0:
            allrows.append((1, 1, 2))  # alternating fixed points
        for m in range(3, n+1):
            if n % m == 0:
                allrows += primitive_cycles[m]
        assert (len(allrows), max(r[0] for r in allrows), max(r[1] for r in allrows)) == (count, p, maxq)
        if n <= 29:
            assert baseline[n][:2] == (count, p)
            tally = Counter()
            for period, _, multiplicity in allrows:
                tally[period] += multiplicity
            assert tally == {j: v for (m, j), v in cycles.items() if m == n}
    assert sizes == list(range(3, 47))
    print('All 44 rows of maxima.txt consistent, including shorter spatial periods.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Use python3 without -O, since the checks use assertions.')
    trace = localchecks()
    if '--trace' in sys.argv:
        print(trace, end='')
    else:
        assert trace == (ROOT/'windows.txt').read_text()
        print('Six finite rewrites and both cyclic exceptions verified.')
        upper()
        checkfamilies()
        allclocks()
        second_order()
        censuschecks()
        for gaps in [(1, 0), (2, 0), (1, 0, 0), (1, 0, 0, 0, 0), (1,)+(0,)*10]:
            print(gaps, prediction(gaps))
