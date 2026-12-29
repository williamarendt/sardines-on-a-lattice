"""Finite hole sets with an occupied infinite exterior. Rows increase south."""
from collections import Counter
from itertools import permutations

DIR = ((0,0),(-1,0),(-1,1),(0,1),(1,1),(1,0),(1,-1),(0,-1),(-1,-1))
A = "21876543"    # 3240
B = "21875643"    # 3234
C = "12876543"    # 720

def table(word):
    """Inverse word -> row/column displacement by count, including zero."""
    return ((0,0),) + tuple(DIR[word.index(str(k))+1] for k in range(1,9))

def step(holes, f):
    """Return absolute coordinates. Every affected source occurs exactly once."""
    source = Counter((r+a,c+b) for r,c in holes for a,b in DIR)
    vr,vc = f[8]
    out = {(r+vr,c+vc) for r,c in source}
    for x,n in source.items():
        if x in holes:
            if n==9:
                out.discard(x)
        else:
            dr,dc=f[8-n]
            out.discard((x[0]+dr,x[1]+dc))
    return out

def canonical():
    for perm in permutations('12345678'):
        if perm[0] == min(perm[::2]) and perm[1]<perm[-1]:
            yield ''.join(perm)

def ids():
    return {w:i for i,w in enumerate(canonical(),1)}

def pairs():
    for perm in permutations('567'):
        tail='8'+''.join(perm)+'43'
        yield '12'+tail, '21'+tail

def check(ok, *info):
    if not ok:
        raise AssertionError(info)
