"""Verify completeness of the lists of asymmetric connected triples."""
from collections import Counter
from itertools import combinations, product
from model import HERE


def orbit(seed):
    result=set()
    for s,a,b in product((0,1),(-1,1),(-1,1)):
        p,q,r=sorted((a*x[s],b*x[1-s]) for x in seed)
        result.add((q[0]-p[0],q[1]-p[1],r[0]-p[0],r[1]-p[1]))
    return result


def verify(t):
    radius=2*t+2
    axis=range(-radius,radius+1)
    pts=[p for p in product(axis,repeat=2) if p!=(0,0)]
    keys=Counter()
    for a,b in combinations(pts,2):
        shapes=orbit(((0,0),a,b))
        if len(shapes)==8:
            keys[min(shapes)]+=1
    expected={7:{8:32192,24:13604},8:{8:50949,24:21591}}
    assert Counter(keys.values())==expected[t]
    winners=[]
    for row in (HERE/'data'/f'triples{t}.txt').read_text().splitlines():
        a,b,c,d,e,f,u,v,count=map(int,row.split())
        seed=((a,b),(c,d),(e,f))
        assert min(a,c,e)==min(b,d,f)==0
        # Deletion fails on a duplicate, a forbidden symmetry or an extra row.
        del keys[min(orbit(seed))]
        if count:
            assert u!=v and sorted(str(u))==sorted(str(v))==list("12345678")
        else:
            assert u==v==0
            winners.append(((1+max(a,c,e))*(1+max(b,d,f)),seed))
    assert not keys and len(winners)==(73 if t==8 else 0)
    if t==8:
        assert sorted(winners)[0]==(18,((0,0),(0,7),(1,8)))
        assert sorted(winners)[1][0]>18
    print(f"Tick {t}: {sum(expected[t].values())} distinct shapes, {len(winners)} positive.")


if __name__=='__main__':
    verify(7)
    verify(8)
