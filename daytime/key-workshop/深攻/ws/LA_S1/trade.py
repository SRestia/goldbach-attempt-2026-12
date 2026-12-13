"""Distinct integer log sizes. Check a nonnegative trade by exact arithmetic."""
import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
from fractions import Fraction
from collections import defaultdict
import sys

def partitions(t,a=1):
    if not t:
        yield ()
        return
    for x in range(a,(t-1)//2+1):
        for p in partitions(t-x,x+1):
            yield (x,)+p
    if t>=a:yield (t,)

def small(p,h):
    if not p:
        yield ()
        return
    yield from small(p[1:],h)
    if p[0]<=h:
        for u in small(p[1:],h-p[0]):
            yield (p[0],)+u

def run(n):
    h=(n-1)//2
    rows={}
    data=[];ii=[];jj=[];P=[];target=[]
    for p in partitions(n):
        if len(p)<2:continue
        j=len(P)
        P.append(p)
        subs=list(small(p,h))
        if len(p)==4 and sum((-1)**len(s)*(n-2*sum(s)) for s in subs)<0:target.append(j)
        for s in subs:
            ii.append(rows.setdefault(s,len(rows)))
            jj.append(j)
            data.append((-1)**len(p))
    A=sp.csc_matrix((data,(ii,jj)),shape=(len(rows),len(P)))
    v=np.zeros(len(P));v[target]=1
    score=np.ones(len(P))
    LP=linprog(score,A_eq=sp.vstack([A,v]),b_eq=np.r_[np.zeros(len(rows)),1],method='highs')
    print('n',n,'dims',A.shape,'targets',len(target),'status',LP.message,flush=True)
    if LP.success:
        wt={P[j]:Fraction(float(x)).limit_denominator(1000000) for j,x in enumerate(LP.x) if x>1e-8}
        check=defaultdict(Fraction)
        for p,x in wt.items():
            for s in small(p,h):check[s]+=(-1)**len(p)*x
        valid=not any(check.values()) and sum(wt.get(P[j],0) for j in target)==1
        print('total',LP.fun,'nonzero',len(wt),'exact feasibility',valid,flush=True)
        if valid and len(wt)<=100:
            for p,x in wt.items():print(p,x)
    else:
        # Try a simple separating system: A.T v >= target.
        d=linprog(np.zeros(len(rows)),A_ub=-A.T,b_ub=-v,bounds=(None,None),method='highs')
        if not d.success:return
        z={s:Fraction(float(d.x[i])).limit_denominator(1000000) for s,i in rows.items()}
        valid=all((-1)**len(p)*sum(z[s] for s in small(p,h))>=v[i] for i,p in enumerate(P))
        print('dual exact',valid,'size',sum(x!=0 for x in z.values()))
        if valid and n<=24:print({s:str(x) for s,x in z.items() if x})
for n in map(int,sys.argv[1:]):run(n)
