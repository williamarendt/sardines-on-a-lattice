"""Generate the figure and table inputs from the data, at a supplied location."""
import sys
from pathlib import Path
from argparse import ArgumentParser
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'experiments'))
from verify import rot,step,X,rows,first

def figures(out):
    out.mkdir(exist_ok=True,parents=True)
    def write(name,r):
        (out/(name+'.tex')).write_text('\n'.join(r)+'\n')
    x='1110011100110011000'
    outrows=[];y=x
    for t in range(818):
        if t in (0,43,817):
            a=7 if t==43 else 0
            assert y==rot(x,a)
            j={0:0,43:-1.21,817:-2.42}[t]
            outrows.append(r'\node[left] at (-.15,%.3f) {$t=%d$};'%(j+.46,t))
            for i,b in enumerate(y):
                color='rust' if (i+a)%19<7 else 'deep'
                if b=='0':color+='!11'
                outrows.append(r'\fill[%s] (%d,%.3f) rectangle ++(.92,.92);'%(color,i,j))
        y=step(y)
    write('Return',outrows)
    y=X('HABB');r=[]
    for t in range(135):
        if t in (0,48,91,134):
            j=(0,48,91,134).index(t)
            shift=(0,16,30,44)[j]
            w=('HABB','HBBA','HBAB','HABB')[j]
            assert rot(y,shift)==X(w)
            r.append(r'\node[left] at (-.4,%.3f) {$%d$};'%(-j*2+.6,t))
            r.append(r'\node[right] at (45.1,%.3f) {$%s$};'%(-j*2+.6,w))
            start=16+11*(w.index('A')-1)
            for i,b in enumerate(rot(y,shift)):
                color='rust' if i<16 else ('sea' if start<=i<start+7 else 'deep')
                if b=='0':color+='!11'
                r.append(r'\fill[%s] (%d,%.3f) rectangle ++(.88,1.25);'%(color,i,-j*2))
        y=step(y)
    write('Encounters',r)
    # Spacetime in the left-moving frame. The updates are computed in
    # the original frame and the t-th row is then rotated t cells right.
    r=[];x=X('HABB')
    for t in range(49):
        y=rot(x,-t)
        names={0:'HABB',25:'BBAH',34:'BAHB',43:'AHBB',48:'HBBA'}
        if t in names:
            assert X(names[t]) in y+y
        for i,b in enumerate(y):
            if b=='1':
                color='deep' if t==0 else ('sea' if y[i]!=last[i] else 'deep!77')
                r.append(r'\fill[%s] (%d,%d) rectangle ++(.94,.94);'%(color,i,t))
        last=y
        x=step(x)
    write('Passage',r)
    data=list(rows('maxima.txt'));graph=[];tab=[]
    for line in data:
        n,_,__,p,q,d,m,x=line
        n=int(n);p=int(p)
        c='sea' if n in (27,34,41,45) else ('rust' if n in (19,29) else 'deep!56')
        graph.append(r'\fill[%s] (%d,0) rectangle ++(.76,%.8f);'%(c,n,p/n))
        if n in (19,27,29,34,41,43,45):
            graph.append(r'\node[above,font=\scriptsize] at (%.2f,%.8f) {%d};'%(n+.38,p/n,n))
    def half(row):
        n,_,__,p,q,d,m,x=row
        if int(n) in (19,29):n=r'\textcolor{rust}{\textbf{'+n+'}}'
        elif int(n) in (27,34,41,45):n=r'\textcolor{sea}{\textbf{'+n+'}}'
        return ' & '.join([n,p,q,d,m])
    for i in range(22):
        tab.append(half(data[i])+' & '+half(data[i+22])+r'\\')
    write('Records',graph);write('Census',tab)
if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--out',type=Path,default=ROOT.parents[1]/'build'/'longwayhome')
    figures(p.parse_args().out)
