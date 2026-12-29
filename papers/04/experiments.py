"""Numerical cross-checks using a full square torus, distinct from model.step."""
import numpy as np
from model import A, B, C, ids, table, pairs, step, check

def frames(word,T):
    # The array records holes. A 2T+3 torus suffices by Paper III, Proposition 2.3.
    d=2*T+3
    q=np.zeros((d,d),dtype=bool)
    q[0,0]=True
    f=table(word)
    yield q[:1,:1].copy()
    for t in range(1,T+1):
        a=q.astype('int8')
        line=a+np.roll(a,1,1)+np.roll(a,-1,1)
        n=8+a-line-np.roll(line,1,0)-np.roll(line,-1,0)
        live=n==0
        for k in range(1,9):
            live |= np.roll((n==k)&~q,f[k],axis=(0,1))
        q=~live
        yield q[np.arange(-t,t+1),:2*t+1]

def width(p,t):
    h=(t+1)//2
    j=8+p
    while 2*j-(8,8,7,6)[(j-p)%4]<h: j+=1
    return j-1

def triangle(t):
    j=np.arange(2, (2*t-4)//3+1)
    return int(np.sum(2*t-3*j-3))

def probe(w,t,h):
    check(h[0].all(),w,t,'edge')
    if w in (A,B,C) and t>=2:
        check(h[:,-1].sum()==1 and h[:-1,-2].all() and not h[-1,-2],w,t,'two columns')
    if w in (A,C) and t>=3:
        expect=[2*t-1] if w==A and t%2==0 else [2*t-3,2*t-1]
        check(np.flatnonzero(h[1]).tolist()==expect,w,t,'row two')
    if w in (A,B) and t>=11:
        p=int(w==B)
        for j in range(2,(2*t-4)//3+1):
            check(np.all(h[j+4:2*t-2*j+1,2*t-j]==(j%2==p)),w,t,j,'sector')
        if t>=48:
            m=(t+1)//2
            j=np.arange(2,2*t+1)
            bad=(h[m:2*t-m+1,2*t-j]!=(j%2==p)).any(axis=0)
            check(int(j[np.flatnonzero(bad)[0]])-1==width(p,t),w,t,'width')

def run(T=384):
    rank=ids()
    lines=['rule1,rule2,first_difference,tick,holes1,holes2,abs_net,different']
    extra=['tick,holes3240,holes3234,holes720,diff3240_3234,diff3240_720,sector_size,wide_triangle_diff,narrow_triangle_diff']
    kept={}
    for s,w in pairs():
        first=None
        for t,(a,b) in enumerate(zip(frames(s,T),frames(w,T))):
            for word,h in [(s,a),(w,b)]:
                probe(word,t,h)
                if word in (A,B,C):
                    kept[word,t]=np.packbits(h)
            if first is None and np.any(a!=b):first=t
        lines.append(','.join(map(str,(rank[s],rank[w],first,t,a.sum(),b.sum(),
                     abs(int(a.sum())-int(b.sum())),(a!=b).sum()))))
    for t in range(1,T+1):
        n=2*t+1
        a,b,c=(np.unpackbits(kept[w,t],count=n*n).reshape(n,n) for w in (A,B,C))
        x=a!=c
        r=np.arange(0,t+1)[:,None]
        col=np.arange(n)
        wide=np.sum(x[t:] & (col>=5) & (col<2*r))
        narrow=np.sum(x[t:] & (col>=t) & (col<2*r))
        extra.append(','.join(map(str,(t,a.sum(),b.sum(),c.sum(),(a!=b).sum(),x.sum(),triangle(t),wide,narrow))))
    return {'pairs.csv':'\n'.join(lines)+'\n','history.csv':'\n'.join(extra)+'\n'}

def cross_check(T=28):
    for group in pairs():
        for w in group:
            f=table(w)
            h={(0,0)}
            for t,q in enumerate(frames(w,T)):
                a,b=np.nonzero(q)
                check(h==set(zip(a-t,b)),w,t,'plane / torus')
                h=step(h,f)
