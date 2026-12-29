"""Local induction in Section 6. Pure Python. All signs are in absolute coordinates."""
from collections import Counter
from itertools import product
from functools import lru_cache
from model import A, B, DIR, table, step, check

# Occupied prefixes in increasing k. The last digit repeats forever.
PREFIX = (
    ('010','101','0','0001','0100010','0000000001'),
    ('001','110','00001','00010','010001','000000010','001000000001'),
)
# m=(j-p) mod 4, p=0 for A and 1 for B.
ZMIN = (-11,-11,-11,-12)
# Each triple stores the unshifted residue j mod 4, z, y.
SKIP = (
    {(1,-9,0),(3,-9,0),(3,-7,0)},
    {(0,-10,0),(0,-9,1),(0,-8,0),(0,-6,0),(1,-11,0),(1,-11,2),
     (2,-10,0),(2,-8,0),(3,-11,0),(3,-7,0)}
)

@lru_cache(maxsize=None)
def bit(p,j,k,i):
    """Return 1 for occupied, 0 for hole, -1 for no assertion."""
    if min(j,k,i)<0 or j>k+i: return 1
    if j==0: return int(i!=0)
    if j==1: return int(k==0)
    y=i-j-4
    if y<0: return -1
    if j<8+p:
        pref=PREFIX[p][j-2]
        return int(pref[min(k,len(pref)-1)])
    m=(j-p)%4
    z=k-2*j
    if z<ZMIN[m] or (j%4,z,y) in SKIP[p]: return -1
    if m==0: return int(-10<=z<=-8)
    if m==1: return int(z==-11 or z>=-7)
    if m==2: return int(z==-7)
    return int(z==-12 or z>=-5)

def patch(p,j,k,i):
    # dr,dc is the coordinate of the input relative to the output in the plane.
    return {(r,c):bit(p,j-2-c,k-1-r,i-1+r)
            for r in range(-2,3) for c in range(-2,3)}

def interval_test(q,f):
    """Conservative disjunction. A certain input term suffices for a one."""
    possible=False
    for cnt,(dr,dc) in enumerate(f):
        r,c=-dr,-dc
        if cnt and q[r,c]==0: continue
        a=[q[r+u,c+v] for u,v in DIR[1:]]
        lo,hi=a.count(1),8-a.count(0)
        if lo<=cnt<=hi: possible=True
        if lo==hi==cnt and (not cnt or q[r,c]==1): return 1
    return -1 if possible else 0

def enumerate_completions(unique,word):
    # Independent target-centred test. Each direction is read from the inverse
    # word, with no count interval and no converted forward displacement table.
    n=0
    for patch_bits,answer in unique.items():
        unresolved=[h for h,b in enumerate(patch_bits) if b==-1]
        for choice in product((0,1),repeat=len(unresolved)):
            cell=list(patch_bits)
            for h,b in zip(unresolved,choice): cell[h]=b
            def count(s):
                return sum(cell[s+d] for d in (-6,-5,-4,-1,1,4,5,6))
            # For N, NE, ..., NW use sources S, SW, ..., SE.
            live=(count(12)==0 or any(cell[s] and count(s)==int(k)
                  for s,k in zip((17,16,11,6,7,8,13,18),word)))
            check(int(live)==answer,'completion',word,patch_bits,choice)
            n+=1
    return n

def check_base(p,f):
    holes={(0,0)}
    for t in range(1,12):
        holes=step(holes,f)
    counts=Counter()
    for j in range(23):
        for k in range(23):
            b=bit(p,j,k,22-k)
            if b<0: continue
            check(b==int((11-k,22-j) not in holes),'initial',p,j,k)
            counts[b]+=1
    return len(holes),counts[0],counts[1]

def run():
    output=[]
    for p,w in enumerate((A,B)):
        f=table(w)
        b=check_base(p,f)
        counts=Counter()
        unique={}
        for j in range(2,17):
            for k in range(50):
                for i in range(j+4,j+33):
                    if (i+k)%2 or i+k<24: continue
                    target=bit(p,j,k,i)
                    if target<0: continue
                    q=patch(p,j,k,i)
                    result=interval_test(q,f)
                    check(result==target,'local',p,j,k,i,q,result,target)
                    counts[target]+=1
                    bits=tuple(q.values())
                    check(unique.setdefault(bits,result)==result,"inconsistent patch")
        output.append(f'{w}  base h11,zero,one {b}  targets zero,one {(counts[0],counts[1])}  distinct patches {len(unique)}  completions {enumerate_completions(unique,w)}')
    return '\n'.join(output)+'\n'

if __name__=='__main__': print(run(),end='')
