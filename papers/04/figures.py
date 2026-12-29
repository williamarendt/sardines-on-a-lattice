"""Draw the five vector figures from freshly computed plane histories."""
from pathlib import Path
import argparse
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from model import A,B,C,step,table
from functools import lru_cache

INK='#103947'; SEA='#006760'; RUST='#A84428'; PALE='#EDF3F1'; LIGHT='#B4C9C6'
BLUE='#2F5467'; SAND='#F5EBDD'; GOLD='#ED9F34'; WHITE='#FFFFFF'
W=448
def page(name,h):
    return Canvas(str(folder/(name+'.pdf')),pagesize=(W,h),invariant=True,pageCompression=1)
def rect(g,x,y,w,h,fill,stroke=None):
    if fill: g.setFillColor(HexColor(fill))
    if stroke: g.setStrokeColor(HexColor(stroke))
    g.rect(x,y,w,h,fill=int(bool(fill)),stroke=int(bool(stroke)))
def txt(g,x,y,t,n=10,color=INK,bold=False,anchor='middle'):
    g.setFillColor(HexColor(color));g.setFont('Helvetica-Bold' if bold else 'Helvetica',n)
    {'middle':g.drawCentredString,'left':g.drawString,'right':g.drawRightString}[anchor](x,y,t)
def line(g,xy,color=INK,lw=.6):
    g.setStrokeColor(HexColor(color));g.setLineWidth(lw)
    path=g.beginPath()
    for i,(x,y) in enumerate(xy):
        (path.lineTo if i else path.moveTo)(x,y)
    g.drawPath(path)
@lru_cache(None)
def run(w,t):
    f=table(w);h={(0,0)}
    for _ in range(t):h=step(h,f)
    return h
def panel(g,x,y,t,s,paint):
    n=2*t+1;step=s/n
    rect(g,x,y,s,s,PALE)
    colors={}
    for i in range(n):
        for c in range(n):
            col=paint(i-t,c)
            if col: colors.setdefault(col,[]).append((c,n-1-i))
    for col,cells in colors.items():
        path=g.beginPath()
        for u,v in cells: path.rect(x+u*step,y+v*step,step,step)
        g.setFillColor(HexColor(col));g.drawPath(path,stroke=0,fill=1)
    g.setLineWidth(.38);rect(g,x,y,s,s,None,LIGHT)
    return lambda r,c:(x+(c+.5)*step,y+(t-r+.5)*step)
def panels(other,t,name):
    g=page(name,162);s=141; y=19
    a=run(A,t);b=run(other,t)
    ab=a-b;ba=b-a
    for ind,(fn,cap) in enumerate([(lambda r,c: None if (r,c) in a else INK,'3240'),
               (lambda r,c: None if (r,c) in b else INK,('3234' if other==B else '720')),
               (lambda r,c: RUST if (r,c) in ab else SEA if (r,c) in ba else None,'Differences')]):
        x=1+(W-s-2)*ind/2
        pos=panel(g,x,y,t,s,fn)
        txt(g,x+s/2,4,cap,10,INK,True)
        if ind==2:
            if other==B:
                tip=(2*t-4)/3
                pts=[pos(6-t,2*t-2),pos(t-4,2*t-2),pos(t-2*tip,2*t-tip)]
            else:pts=[pos(t,t),pos(t/2,t),pos(t,2*t)]
            for color,breadth in [(WHITE,2.1),(GOLD,1.1)]:line(g,pts+[pts[0]],color,breadth)
    g.save()
def holes5():
    g=page('five',96)
    for i,cap in enumerate(['Initial holes','Northwest','North','Northeast']):
        d=15;x=16+112*i
        txt(g,x+2.5*d,82,cap,10,INK,True)
        for v in range(3 if not i else 1):
            for u in range(5):
                hole=((v==1 and u in (0,2)) or (v==2 and u<3)) if not i else u!=i-1
                rect(g,x+u*d,59-v*d,d-1,d-1,PALE if hole else (RUST if i else INK))
        if i:
            txt(g,x+2.5*d,39,'12 classes',9,SEA)
        txt(g,x+2.5*d,9,'Columns  -1  to  3' if not i else 'Fills column '+str(i-2),9,BLUE)
    g.save()
def slopes():
    g=page('sector',195)
    t=48;s=167;y=17;x=18
    a=run(A,t)
    pos=panel(g,x,y,t,s,lambda r,c: None if (r,c) in a else INK)
    for col,lw in [(WHITE,2.7),(RUST,1.35)]:
        u=(2*t-4)/3
        v=[pos(6-t,2*t-2),pos(t-4,2*t-2),pos(t-2*u,2*t-u)]
        line(g,v+[v[0]],col,lw)
    txt(g,x+s/2,2,'Rule 3240 at tick 48',9.7,INK,True)
    x=249
    rect(g,x,y,s,s,PALE,LIGHT)
    pt=lambda j,k:(x+s-(j+.5)*s/97,y+(k+.5)*s/97)
    def fill(q,color):
        path=g.beginPath()
        for h,p in enumerate(q):(path.lineTo if h else path.moveTo)(*p)
        path.close();g.setFillColor(HexColor(color));g.drawPath(path,stroke=0,fill=1)
    v=[pt(2,90),pt(2,4),pt(u,2*u)]
    fill(v,'#B9DCD6')
    line(g,v+[v[0]],SEA,1)
    u=16
    v=[pt(2,90),pt(2,6),pt(u,48)]
    fill(v,'#F1C9AC');line(g,v+[v[0]],RUST,1)
    for j in (0,16,32,48):
        X=pt(j,0)[0];line(g,[(X,y+s),(X,y+s+2.6)]);txt(g,X,y+s+4,str(j),8)
    txt(g,x+28,y+s-16,'Column index j',9,INK)
    line(g,[(x+84,y+s-24),(x+18,y+s-24)],INK,.8)
    line(g,[(x+22,y+s-21),(x+18,y+s-24),(x+22,y+s-27)],INK,.8)
    txt(g,x+49,110,'Larger triangle',9.8,SEA,True)
    line(g,[(x+86,108),pt(24,56)],SEA,.75)
    txt(g,x+52,75,'Direct proof',9.8,RUST,True)
    line(g,[(x+85,75),pt(8,40)],RUST,.75)
    txt(g,x+s/2,2,'Two certified regions',9.7,INK,True)
    g.save()
def lower():
    g=page('boundary',186)
    t=64
    for p,w in enumerate((A,B)):
        h=run(w,t);x=18+225*p;y=24;d=5
        rect(g,x,y,37*d,27*d,PALE)
        for k in range(8,35):
            for j in range(2,39):
                if (t-k,2*t-j) not in h:rect(g,x+(38-j)*d,y+(k-8)*d,d,d,INK)
        for j in range(9,22):
            b=2*j-(8,8,7,6)[(j-p)%4]
            if 8<=b<=34:
                g.setLineWidth(.85);rect(g,x+(38-j)*d+.3,y+(b-8)*d+.3,d-.6,d-.6,None,GOLD)
        for j in (34,26,18,10,2):
            txt(g,x+(38-j+.5)*d,y-12,str(j),8.2)
        for k in (8,16,24,32):txt(g,x-4,y+(k-8+.5)*d-2.7,str(k),8.2,INK,False,'right')
        txt(g,x+92.5,170,'Rule '+('3240' if p==0 else '3234'),10.4,INK,True)
        txt(g,x+92.5,1,'Distance from the right edge',8,BLUE)
    g.save()
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,default=Path(__file__).resolve().parents[2]/'build'/'04')
    folder=parser.parse_args().out
    folder.mkdir(parents=True,exist_ok=True)
    panels(B,64,'opening');holes5();slopes();lower();panels(C,64,'common')
    print('Wrote figures to',folder)
