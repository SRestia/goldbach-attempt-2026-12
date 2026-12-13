"""Finite partitions for hypotheses on the short quotient cutoff. Exploratory."""
import os
import sys
sys.path.insert(0,os.path.join(os.path.dirname(__file__),"bridge"))
from lp_atoms import *
def examine(n,minp,detail=False):
    cap=(n-1)//2
    tags=[p for i in range(cap+1) for p in pt(i,minp)]
    parts=pt(n,minp)
    index={p:i for i,p in enumerate(tags)}
    rows=[]; cols=[]; vals=[]
    for k,p in enumerate(parts):
        u=Counter(p)
        for c in product(*(range(v+1) for v in u.values())):
            tag=tuple(v for v,h in zip(u,c) for _ in range(h))
            if sum(tag)>cap: continue
            rows.append(index[tag]);cols.append(k)
            vals.append(prod(1/(v**(j-h)*factorial(j-h)) for (v,j),h in zip(u.items(),c)))
    a=coo_matrix((vals,(rows,cols)),shape=(len(tags),len(parts))).tocsr()
    assert len(parts[-1])==1
    out=linprog([0]*(len(parts)-1)+[1],A_eq=a,b_eq=np.zeros(len(tags)),bounds=[(-1,3)]*(len(parts)-1)+[(-100,None)],method='highs')
    z=out.eqlin.marginals/coefs(tags)/n
    if z[0]<0:z=-z
    print(n,minp,round(minp/n,4),a.shape,"cost",round(-out.fun,6),"max coefficient",np.max(np.abs(z)), "changed",sum(abs(v-(-1)**len(t))>.001 for t,v in zip(tags,z)),flush=True)
    if detail:
        for t,v in zip(tags,z):
            if abs(v-(-1)**len(t))>.001:print(t,round(v,4))
if __name__=='__main__':
    for m in sys.argv[2:]:examine(int(sys.argv[1]),abs(int(m)),int(m)<0)


