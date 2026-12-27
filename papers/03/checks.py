"""Small proof checks and the full picture census for Paper III."""
from collections import Counter, defaultdict
from itertools import combinations
from operator import itemgetter
from model import D, forward, read_counts, step, movie


def split(x, rows, times):
    groups = defaultdict(list)
    key = itemgetter(*times)
    for i in rows:
        groups[key(x[i])].append(i)
    return groups


def separates(x, rows, times):
    key = itemgetter(*times)
    return len({key(x[i]) for i in rows}) == len(rows)


def proofs(x):
    for t in range(1,10):
        blocks = split(x,x,range(1,t+1))
        sizes = list(map(len,blocks.values()))
        print(t,len(blocks),sizes.count(1),max(sizes),sum(n*(n-1)//2 for n in sizes))
        if t==8:
            assert sorted(b for b in blocks.values() if len(b)>1)==[
                [150,1350],[1137,2370],[2263,4888],[2266,2368],[2324,2423],[2564,3624]]
    assert len(blocks)==5040
    assert separates(x,x,(49,100))
    assert len({v[100] for v in x.values()})==3629
    for a,b,k in [(858,4787,[5]),(2705,3972,[6]),(2760,3978,[7]),
                  (986,3241,[8]),(150,1350,[9]),(504,3982,[2,3]),
                  (1993,4988,[1,2,4]),(767,3112,[3,4])]:
        assert [t for t in range(1,10) if x[a][t]!=x[b][t]]==k
    for s in [(2,4,6),(7,11),(41,)]:
        assert [i for i in x if all(x[i][j]==x[3240][j] for j in s)]==[3240]
    assert max(abs(x[417][j]-x[2907][j]) for j in range(1,19))==2
    assert all(len({v[t] for v in x.values()})<5040 for t in range(1,101))
    for t in range(1,43):
        matches = [j for j,v in x.items() if v[t]==x[3240][t]]
        if t<41: assert len(matches)>1
        if t==41: assert matches==[3240] and x[3240][t]==4711
        if t==42: assert matches==[273,1190,3240,3244,4210,4638]
    for k,end in [(1,41),(2,11),(3,6)]:
        for t in range(k,end+1):
            if any(sum(itemgetter(*s)(z)==itemgetter(*s)(x[3240]) for z in x.values())==1
                   for s in combinations(range(1,t+1),k)):
                assert t==end
                break
        else: raise AssertionError(k)
    # Project all indistinguishable pairs onto each possible first batch.
    for length in range(1,5):
        counts = {}
        for p in combinations(range(1,length+5),length):
            groups = split(x,x,p)
            bad = set(groups)
            for q in combinations(range(p[-1]+1,10),5-length):
                bad = {v for v in bad if not separates(x,groups[v],q)}
            counts[p]=len(bad)
        assert min(counts.values())==[3,2,1,3][length-1]
        assert [a for a,b in counts.items() if b==min(counts.values())]==[
            [(1,)], [(3,5)], [(2,4,5),(3,4,5)], [(3,5,6,7)]][length-1]
    for v,g in split(x,x,[3]).items():
        assert separates(x,g,(4,5,6,7,8) if v==29 else (5,6,7,8,9))
    blocks = split(x,x,(3,4,5))
    assert len(blocks)==1546 and sum(len(g)==1 for g in blocks.values())==627
    for v,g in blocks.items():
        if not any(separates(x,g,s) for s in combinations(range(6,10),2)):
            assert v==(24,41,62)
            for z,group in split(x,g,[7]).items():
                assert separates(x,group,[8 if z==118 else 9])
        else: assert v!=(24,41,62)
    def win(group,start,k):
        if len(group)<2: return True
        if not k: return False
        return any(all(win(g,t+1,k-1) for g in split(x,group,[t]).values())
                   for t in range(start,10))
    A = [150,1350,2550,2585,2705,3972]
    B = [1109,3074,3152,3323,3998,4005,4230]
    assert not win(A,5,2) and not win(B,5,2)
    assert not win(A+B+[767,3112,504,3982,1993,4988],1,4)
    for v,g in split(x,x,[29]).items():
        assert any(separates(x,g,[j]) for j in range(30,40))


def rotations(holes):
    for sign in (1,-1):
        a=[(r,sign*c) for r,c in holes]
        for _ in range(4):
            yield tuple(sorted(a))
            a=[(c,-r) for r,c in a]


def pictures(data):
    # Intern the absolute pictures. Each history uses one common isometry.
    frame_maps=[{} for _ in range(6)]
    singles=[set() for _ in range(6)]
    histories=[set() for _ in range(6)]
    for word,seq in data.values():
        w=forward(word)
        y,z=D[int(w[-1])-1]
        history=[() for _ in range(8)]
        h={(0,0)}
        for t in range(1,10):
            h,_=step(h,w)
            assert len(h)==seq[t]
            if t>6: continue
            index=frame_maps[t-1]
            absolute={(i+t*y,j+t*z) for i,j in h}
            labels=[index.setdefault(g,len(index)) for g in rotations(absolute)]
            history=[p+(k,) for p,k in zip(history,labels)]
            singles[t-1].add(min(labels))
            histories[t-1].add(min(history))
    assert list(map(len,singles))==[8,366,3129,4893,5039,5040]
    assert list(map(len,histories))==[8,366,3138,4896,5039,5040]
    assert len(frame_maps[-1])==40320


def pair_tests(data):
    a=b={(0,0)}
    for t,delta in enumerate((0,0,0,2,6,14,24,38,55),1):
        a,f=step(a,forward(data[150][0]))
        b,g=step(b,forward(data[1350][0]))
        assert len(a^b)==delta
        if t==5: assert (f,g)==(2,4)
    g=list(movie(forward(data[2647][0]),6))
    h=list(movie(forward(data[3247][0]),6))
    assert g[:6]==h[:6] and (len(g[6]),len(h[6]))==(88,90)
    for left,right,t,values in [('15487632','15323478',12,(374,369)),
                                ('15267634','15867634',18,(446,447))]:
        g=list(movie(left,t))
        h=list(movie(right,t))
        assert all(len(a)==len(b) for a,b in zip(g[:-1],h[:-1]))
        if t==18: assert g[:-1]==h[:-1]
        assert (len(g[-1]),len(h[-1]))==values
    for t,h in enumerate(movie('13653342',30)):
        if not t: continue
        shape={(t-2*m,x) for m in range(1,t+1) for x in range(-m,m+1)}
        shape.update((t-2*m+1,x) for m in range(1,t+1) for x in (-m,m))
        shape.add((t-1,0))
        assert h==shape


def clipped(left,right,cut,period):
    # Finite pattern certificate for the two pairs. Check every square at
    # every required size, including absence of a hole at unmarked sites.
    cache={}
    end=3*(cut+5+period-1)
    for t,(a,b) in enumerate(zip(movie(left,end),movie(right,end))):
        assert a==b
        for r in range(2*t+1):
            for c in range(2*t+1):
                k=(r%period,c%period,t%period)+tuple(
                    min(cut,max(-cut,z)) for z in (r,c,2*t-r,2*t-c,r-c,r+c-2*t))
                bit=(r-t,c-t) in a
                assert cache.setdefault(k,bit)==bit
        if left=='11278643' and t>=13: assert len(a)==2*t*t+7*t-6
        if left=='11522467' and t>=4:
            assert 4*len(a)==9*t*t+(17+t%2)*t-[8,11,6,11][t%4]
    print(left,right,end,len(cache))


def main():
    data=read_counts()
    proofs({j:v[1] for j,v in data.items()})
    pictures(data)
    pair_tests(data)
    clipped('11278643','11288643',11,2)
    clipped('11522467','11532467',7,4)
    print("Checked prefix, batch, image, pair and infinite-pattern certificates.")


if __name__=='__main__':
    main()
