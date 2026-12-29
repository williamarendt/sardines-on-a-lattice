"""Enumerate the two single-hole tests and all first-row masks independently."""
from itertools import permutations, product
from collections import Counter
from model import table, ids, DIR, step, check

def edge_test(f):
    a=step({(0,0)},f)
    if min(r for r,c in a)!=-1 or {c for r,c in a if r==-1}!={0,1,2}: return 0
    b=step(a,f)
    if min(r for r,c in b)!=-2 or {c for r,c in b if r==-2}!=set(range(5)): return 1
    return 2

def local_masks():
    # The target is (-1,0) and all rows above 0 are occupied.
    cases=[]
    for bits in product(range(2),repeat=10):
        a,b=bits[:5],bits[5:]
        left,right=8-sum(a[:3]),8-sum(a[2:])
        # The next three entries describe sources in the old top row.
        lower=tuple(0 if a[u+1] else 8-sum(a[u:u+3])-sum(b[u:u+3]) for u in range(3))
        interval=sum(a)==0 or a.index(1)+a[::-1].index(1)+sum(a)==5
        cut=a[2] and not a[3] and a[4] and all(b[2:])
        cases.append((left,right,*lower,interval,bool(left==8 or cut)))
    return sorted(cases,key=lambda case: not case[-2])

def run():
    catalogue=ids()
    masks=local_masks()
    observed=Counter()
    group=[]
    for w in permutations('12345678'):
        word=''.join(w)
        f=table(word)
        level=edge_test(f)
        observed[level]+=1
        check((level>=1)==(f[8]==DIR[3] and f[7][0]==1),word,'first tick')
        criterion=f[5]!=DIR[7] and f[6]!=DIR[7] and (f[7]==DIR[4] or f[6][0]==1)
        check((level==2)==(level>=1 and criterion),word,'second tick')
        if f[8]!=DIR[3]: continue
        # The three sources above the target all move east. The target has
        # nonzero count. The other five possible arrivals are tested directly.
        for left,right,l,m,r,interval,occupied in masks:
            hit=(f[left]==DIR[3] or f[right]==DIR[7] or f[l]==DIR[2]
                 or f[m]==DIR[1] or f[r]==DIR[8])
            if hit!=occupied:
                if not interval: observed['interval']+=1
                break
        else:
            observed['interval']+=1
            group.append(catalogue[word])
    result=[sum(observed[i] for i in [0,1,2]),observed[1]+observed[2],observed[2],observed['interval'],len(group)]
    check(result==[40320,2160,864,36,12],result)
    return ('oriented, tick1, tick2, intervals, full = '+str(result)+'\n'
            +'Paper I edge ranks = '+str(sorted(group))+'\n')
if __name__=='__main__':print(run(),end='')
