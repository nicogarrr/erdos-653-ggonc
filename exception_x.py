from functools import lru_cache
from collections import Counter
from itertools import product
from time import monotonic
from sympy import QQ, Poly, Symbol, CRootOf
from sympy.polys.rings import ring
from sympy.polys.groebnertools import groebner
from generic_x import K,x,layouts,gauss,CELLS
from generic_resolve import Zpoly
from core import check_nums
from z3 import Real,RealVal,Tactic,simplify,And,Or,Distinct,sat,unknown
import argparse

xi=Symbol('x');xr=x.numer

def flag(*args):print(*args,flush=True)

@lru_cache(None)
def factors(pol):
    return tuple(f for f,_ in pol.factor_list()[1])

@lru_cache(None)
def data_f(p):
    if p.degree()==1:
        a=-p.get((0,),0)/p[(1,)]
        return QQ,a
    sp=Poly(p.as_expr(xi),xi,domain=QQ)
    if not sp.count_roots():return None
    F=QQ.algebraic_field(CRootOf(sp,0))
    return F,F.unit

@lru_cache(None)
def conv(p,pol):
    F,a=data_f(p)
    if F==QQ:return pol.numer(a)/pol.denom(a)
    return F.dtype(pol.numer.to_dense(),F.mod.to_list(),QQ)/F.dtype(pol.denom.to_dense(),F.mod.to_list(),QQ)

def linear(p,rows):
    F,a=data_f(p);one=F.one;piv={}
    for row in rows:
        R=[conv(p,c) for c in row]
        for j in range(7):
            c=R[j]
            if not c:continue
            if j not in piv:
                piv[j]=[r/c if r else r for r in R];break
            u=piv[j]
            R=[r-p*c if p else r for r,p in zip(R,u)]
        else:
            if R[-1]:return None
    return piv

def polys(p,piv,j,z,ed):
    F,a=data_f(p)
    free=sorted(set(range(7))-set(piv)); names=[f'f{k}' for k in free]
    B,*symbols=ring(names,F)
    vs=[B.zero]*7+[B.one]
    for k,v in zip(free,symbols):vs[k]=v
    for k,row in sorted(piv.items(),reverse=True):vs[k]= -sum((t*u for l,(t,u) in enumerate(zip(vs,row)) if k!=l and u),B.zero)
    u,v,w,*d=vs[:7];r=[B.one,u];s=[B.one,v,w]
    if len(set(d))!=4 or any(not val or val==B.one for val in (u,v,w)) or v==w:return ('nondistinct',)
    pos=[u,v,w-v]+d
    xx=[(r[i]-s[k]+1)/2 for i,k in CELLS]
    h=[r[i]-xx[c]**2 for c,(i,k) in enumerate(CELLS)]
    pos+=h
    if any(not f for f in pos):return ('zero pos',)
    if F==QQ and any(f.is_ground and f.LC<=0 for f in pos):return ('nonpos',)
    full=[k for k in range(6) if k not in (j,z)]
    equations=[(d[a1]-d[a2])**2-16*h[z]*h[k] for k,(a1,a2) in zip(full,ed)]
    equations=[f for f in equations if f]
    if any(f.is_ground for f in equations):return ('const eq',)
    if len(free)==1 and equations:
        g=equations[0]
        for f in equations[1:]:
            g=g.gcd(f)
            if g.is_ground:return ('gcd const',)
        equations=[g]
    elif equations:
        equations=groebner(equations,B)
        if any(f.is_ground for f in equations):return ('unit ideal',)
    mu=None if j==z else r[CELLS[z][0]]+r[CELLS[j][0]]-2*a*xx[j]
    return ('nontriv',B,symbols,vs,d,h,pos,eqs_key(equations),mu)

def eqs_key(items):return tuple(items)

def inspect(p,data,j,z,timeout):
    _,B,free,vs,d,h,pos,eqs,mu=data
    F,a=data_f(p);X=Real('x'); params=[Real(str(s)) for s in free]
    def k2z(c):
        if F==QQ:return RealVal(str(c))
        terms=c.to_list()[::-1]
        return sum((RealVal(str(t))*X**i if i else RealVal(str(t)) for i,t in enumerate(terms) if t),RealVal(0))
    def z2(f):
        out=RealVal(0)
        for mons,c in f.items():
            t=k2z(c)
            for exp,l in zip(mons,params):
                if exp:t*=l**exp
            out+=t
        return simplify(out)
    s=Tactic('qfnra-nlsat').solver();s.set(timeout=timeout)
    if F!=QQ:s.add(Zpoly(p,X)==0)
    u,v,w=map(z2,vs[:3]);db=list(map(z2,d))
    s.add(Distinct(*db),u!=1,v!=1,w!=1,*(z2(f)>0 for f in pos),*(z2(f)==0 for f in eqs))
    if mu is not None:
        f=z2(mu);g=z2(4*h[z]*h[j]);s.add(Or(*[(f-a)**2==g for a in db]))
    out=[]
    while (a:=s.check())==sat:
        m=s.model();vals=[m.eval(k,model_completion=True) for k in [u,v,w]]
        R=[check_nums(*vals,(j,),(sign,)) for sign in ([1] if j==z else [1,-1])]
        out.append((R,[q.sexpr() for q in vals]))
        if len(out)>8:return 'cap',out
        s.add(Or(*[f!=k for f,k in zip([u,v,w],vals)]))
    return str(a),out

def xpossible(p,z):
    F,a=data_f(p)
    if F==QQ:return (z!=0 or a==QQ(1,2)) and (z>2 or -1<a<1) and (z!=3 or a>0)
    if z==0:return False
    if z<=2 or z==3:
        sp=Poly(p.as_expr(xi),xi,domain=QQ)
        if z<=2:return sp.count_roots(-1,1)>0
        return sp.count_roots(0,None)>0
    return True

def exceptions(j,z,timeout,fixed=None):
    ct=Counter();checked=set();tt=monotonic()
    if fixed is not None and not xpossible(xr-fixed,z):return ct
    for pt,ed,M in layouts((j,),z,fixed=fixed):
        if fixed is None:
            piv,ex,contr=gauss(M)
            pp={p for p0 in ex for p in factors(p0) if p not in (xr,xr-1) and data_f(p) and xpossible(p,z)}
        else: pp={xr-fixed}
        for p in sorted(pp,key=str):
            P=linear(p,M)
            if P is None:ct['linear incompatible']+=1;continue
            ct[f'free {7-len(P)}']+=1
            res=polys(p,P,j,z,ed)
            if res[0]!='nontriv':ct[res[0]]+=1;continue
            out=inspect(p,res,j,z,timeout)
            ct[out[0]]+=1
            for R,d in out[1]:
                key=repr((R,d))
                if key not in checked:
                    checked.add(key);flag('models',j,z,p,ed,R,d)
            if out[0]!='unsat':flag('open',j,z,p,pt,ed,out[0])
    flag('done',j,z,dict(ct),round(monotonic()-tt,3))
    return ct

if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('--j',type=int);cli.add_argument('--z',type=int);cli.add_argument('--timeout',type=int,default=1200);cli.add_argument('--fixed',type=int,choices=(0,1));a=cli.parse_args()
    c=Counter()
    for j,z in product(range(6),repeat=2):
        if a.j is not None and a.j!=j:continue
        if a.z is not None and a.z!=z:continue
        c.update(exceptions(j,z,a.timeout,a.fixed))
    flag(c)
