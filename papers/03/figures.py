"""Write exact TikZ panels for main.tex. Pass an output directory, if desired."""
import sys
from pathlib import Path
from model import read_counts, forward, movie

out=Path(sys.argv[1] if len(sys.argv)>1 else 'build/03')
out.mkdir(exist_ok=True,parents=True)
data=read_counts()


def runs(grid,colour):
    lines=[]
    for r,row in enumerate(grid):
        j=0
        while j<len(row):
            if row[j]!=colour:
                j+=1
                continue
            a=j
            while j<len(row) and row[j]==colour:
                j+=1
            lines.append(f"({a},{r}) rectangle ({j},{r+1})")
    return '\n'.join(lines)


def panel(name,table,t,seed=((0,0),),second=None,grid=True):
    h=list(movie(table,t,seed))[-1]
    if second:
        g=list(movie(second,t,seed))[-1]
    w=max(c for _,c in seed)+2*t+1
    n=max(r for r,_ in seed)+2*t+1
    rows=[]
    for r in range(n):
        row=[]
        for c in range(w):
            p=(r-t,c-t)
            if second:
                row.append('sand' if (p in h)==(p in g) else ('rust' if p in h else 'sea'))
            else:
                row.append(('rust' if t==0 else 'sand') if p in h else 'deep')
        rows.append(row)
    with (out/(name+'.tex')).open('w') as f:
        back='sand' if second else 'deep'
        print(fr'\fill[{back}] (0,0) rectangle ({w},{n});', file=f)
        for colour in ('sand','rust','sea'):
            if colour==back: continue
            path=runs(rows,colour)
            if path: print(r'\fill['+colour+'] '+path+';',file=f)
        if grid:
            print(r'\draw[deep!55!sand,line width=.14pt,opacity=.53]',file=f)
            for c in range(1,w): print(f'({c},0) -- ({c},{n})',file=f)
            for r in range(1,n): print(f'(0,{r}) -- ({w},{r})',file=f)
            print(';',file=f)
        print(fr'\draw[deep!65,line width=.27pt] (0,0) rectangle ({w},{n});',file=f)


one=forward(data[150][0])
two=forward(data[1350][0])
panel('First',one,8)
panel('Second',two,8)
panel('Difference',one,8,second=two)
for i,t in enumerate((3,6,9)):
    panel('Ladder'+str(i),'13653342',t)
for i,w in enumerate(('11278643','11532467')):
    panel('Twin'+str(i),w,24,grid=False)
for i,s in enumerate([((0,0),(0,6),(6,2)),((0,0),(7,4),(5,8)),((0,0),(5,10),(8,6))]):
    panel('Seed'+str(i),'12345678',0,s)
    panel('Test'+str(i),forward(data[3240][0]),8,s)
