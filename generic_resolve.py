import time,argparse
from collections import Counter,defaultdict
from itertools import product
from generic_x import K, x, L, mul, add, difference, gauss, layouts, CELLS
from sympy import Poly, QQ
from z3 import Real, RealVal, Tactic, simplify, Distinct, Or, And, sat
from core import check_nums

R=K.ring

def resolve(piv):
    V=[K(0)]*7+[K(1)]
    for j,row in sorted(piv.items(),reverse=True):V[j]=-sum((c*v for k,(c,v) in enumerate(zip(row,V)) if k!=j and c),K(0))
    return V

def data(U,V,W,z):
    p=[K(1),U];q=[K(1),V,W]
    A=p[CELLS[z][0]]
    X=[(p[i]-q[j]+1)/2 for i,j in CELLS]
    H=[p[i]-X[k]**2 for k,(i,j) in enumerate(CELLS)]
    return p,q,A,X,H

def rational_gcd(vals,j,z,ed):
    U,V,W,*D,const=vals
    p,q,a,X,H=data(U,V,W,z)
    full=[k for k in range(6) if k not in (j,z)]
    poly=R.zero
    for k,(i,ip) in zip(full,ed):
        eq=(D[i]-D[ip])**2-16*H[z]*H[k]
        if eq:
            poly=poly.gcd(eq.numer)
            if poly.degree()==0:return poly
    # A singleton not used as the viewer contributes one more required class.
    if j!=z:
        mu=a+p[CELLS[j][0]]-2*x*X[j]
        if poly:
            cand=R.one
            for dj in D:
                eq=(mu-dj)**2-4*H[z]*H[j]
                if not eq:
                    cand=poly;break
                cand=cand.lcm(poly.gcd(eq.numer))
            poly=poly.gcd(cand)
    return poly

def Zpoly(p,X):
    return sum((RealVal(str(c))*X**i[0] if i[0] else RealVal(str(c)) for i,c in p.items()),RealVal(0))

def inspect(vals,j,z,ed,P,sgn):
    zz=Real('x');radii=[simplify(Zpoly(h.numer,zz)/Zpoly(h.denom,zz)) for h in vals[:7]]
    U,V,W,*D=radii
    r=[RealVal(1),U];q=[RealVal(1),V,W]
    A=r[CELLS[z][0]]
    X=[(r[i]-q[k]+1)/2 for i,k in CELLS]
    H=[r[i]-X[k]**2 for k,(i,k0) in enumerate(CELLS)]
    full=[k for k in range(6) if k not in (j,z)]
    S=Tactic('qfnra-nlsat').solver();S.set(timeout=1500)
    S.add(zz!=0,zz!=1,U>0,V>0,W>V,U!=1,V!=1,W!=1,Distinct(*D),*(d>0 for d in D),*[h>0 for h in H])
    S.add(*[Zpoly(h.denom,zz)!=0 for h in vals[:7] if h.denom.degree()>0])
    if P:S.add(Zpoly(P,zz)==0)
    S.add(*[(D[i]-D[ip])**2==16*H[z]*H[k] for k,(i,ip) in zip(full,ed)])
    if j!=z:
        mu=A+r[CELLS[j][0]]-2*zz*X[j]
        S.add(Or(*[And((mu-d)**2==4*H[z]*H[j],sgn*(mu-d)>=0) for d in D]))
    out=[]
    while (ans:=S.check())==sat:
        m=S.model();vs=[m.eval(t) for t in radii[:3]]
        out.append((check_nums(*vs,(j,),(sgn,)),[q.sexpr() for q in vs]))
        if len(out)>4:return 'CAP',out
        S.add(Or(*[r!=v for r,v in zip(radii[:3],vs)]))
    return str(ans),out

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--j',type=int);p.add_argument('--z',type=int);p.add_argument('--sweep',type=int,default=0);p.add_argument('--noinspect',action='store_true');args=p.parse_args()
    t0=time.monotonic()
    allct=Counter()
    for j,z in product(range(6),repeat=2):
        if args.j is not None and args.j!=j:continue
        if args.z is not None and args.z!=z:continue
        if args.sweep and j%4+1!=args.sweep:continue
        ct=Counter();exceptions=set();polys=set()
        for pt,ed,M in layouts((j,),z):
            piv,ex,contr=gauss(M)
            exceptions.update(ex)
            if contr:
                ct['incompat']+=1;continue
            if len(piv)<7:
                ct[f'free_{7-len(piv)}']+=1;continue
            vals=resolve(piv)
            if len(set(vals[3:7]))!=4:
                ct['same bin']+=1;continue
            if any(not v or v==1 for v in vals[:3]) or vals[1]==vals[2]:
                ct['same radius']+=1;continue
            P=rational_gcd(vals,j,z,ed)
            if P and P.degree()==0:
                ct['gcd const']+=1;continue
            ct[f'gcd {P.degree() if P else "IDENTITY"}']+=1
            if P:polys.add(P)
            if args.noinspect:continue
            for sgn in [1] if j==z else [1,-1]:
                status,models=inspect(vals,j,z,ed,P,sgn)
                ct[status]+=1
                for Rv,vs in models:print('model',j,z,sgn,ed,Rv,vs,flush=True)
                if status!='unsat':print('open',j,z,sgn,ed,status,P,flush=True)
        allct.update(ct)
        print(j,z,dict(ct),'exceptions',len(exceptions),'nonconst',len(polys),round(time.monotonic()-t0,2),flush=True)
    print(allct)
