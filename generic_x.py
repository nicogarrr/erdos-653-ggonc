from itertools import combinations,product
from collections import Counter
import argparse,time
from sympy import QQ
from sympy.polys.fields import field
from core import CELLS
from core import unique_edges

K,x=field('x',QQ)
N=8

def L(j,v=1):return tuple(K(v if i==j else 0) for i in range(N))
def add(*ls):return tuple(map(sum,zip(*ls)))
def mul(s,v):return tuple(c*v for c in s)
def difference(a,b):return add(a,mul(b,-1))

def gauss(rows):
    piv={};exceptions=[];contradiction=False
    for row in rows:
        for j in range(N-1):
            q=row[j]
            if not q:continue
            if j not in piv:
                if q.numer.degree()>0:exceptions.append(q.numer.monic())
                piv[j]=mul(row,1/q);break
            row=tuple(x-y*q for x,y in zip(row,piv[j]))
        else:
            if row[-1]:
                if row[-1].numer.degree()>0:exceptions.append(row[-1].numer.monic())
                contradiction=True
                break
    return piv,exceptions,contradiction

def layouts(js,z,fixed=None):
    p=[L(7),L(0)];q=[L(7),L(1),L(2)];ds=[L(i) for i in range(3,7)]
    ri,rj=CELLS[z];a,b=p[ri],q[rj]
    m=mul(difference(a,L(7,x*x)),4)
    xs=[mul(add(p[i],mul(q[j],-1),L(7)),QQ(1,2)) for i,j in CELLS]
    mu=[add(a,p[i],mul(xs[k],-2*x)) for k,(i,j) in enumerate(CELLS)]
    full=[k for k in range(6) if k not in js and k!=z]
    partial=[difference(xs[z],L(7,x))]
    if z in js:
        anchored=[a,b];patterns=[(0,0),(0,1)]
    else:
        anchored=[a,b,m];patterns=[(0,0,0),(0,0,1),(0,1,0),(0,1,1),(0,1,2)]
    edges=list(combinations(range(4),2))
    edge_eqs={(k,pair):difference(add(*[ds[j] for j in pair]),mul(mu[k],2)) for k in full for pair in edges}
    for pt in patterns:
        base=partial+[difference(h,ds[i]) for h,i in zip(anchored,pt)]
        free=range(max(pt)+1,4)
        for ed in unique_edges([edges]*len(full),free):
            if any(ed[i]==ed[j] and ((fixed!=0 and CELLS[full[i]][0]==CELLS[full[j]][0]) or (fixed!=1 and CELLS[full[i]][1]==CELLS[full[j]][1])) for i,j in combinations(range(len(full)),2)):continue
            yield pt,ed,base+[edge_eqs[k,e] for k,e in zip(full,ed)]

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--j',type=int,default=0);ap.add_argument('--z',type=int,default=4);args=ap.parse_args()
    tt=time.monotonic();cts=Counter();exs=Counter()
    for pt,ed,M in layouts((args.j,),args.z):
        piv,ex,contr=gauss(M);cts['incompatible' if contr else f'free={7-len(piv)}']+=1;exs.update(set(ex))
    print(cts,'exceptions',len(exs),'deg',Counter(e.degree() for e in exs),round(time.monotonic()-tt,4),flush=True)
    print(exs.most_common(30))
