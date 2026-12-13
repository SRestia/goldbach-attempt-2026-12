"""Exploratory partition LP with one marked factor and two free blocks."""
import os,sys
sys.path.insert(0,os.path.join(os.path.dirname(__file__),"bridge"))
from lp_atoms import *
def examine(n,minp,g):
    cap=(n-1)//2
    tags=[p for i in range(cap+1) for p in pt(i,minp)]
    extra=[(p,x) for p in range(minp,int(g*n)+1) for x in range(cap+1-p,(n-p)//2+1)]
    parts=pt(n,minp)
    d=coefs(parts)*n
    index={p:i for i,p in enumerate(tags)}
    xidx={p:i+len(tags) for i,p in enumerate(extra)}
    rows=[]; cols=[]; vals=[]
    def add(row,k,w):
        rows.append(row);cols.append(k);vals.append(w*d[k])
    for k,p in enumerate(parts):
        u=Counter(p)
        for c in product(*(range(v+1) for v in u.values())):
            tag=tuple(v for v,h in zip(u,c) for _ in range(h))
            x=sum(tag)
            if x>cap: continue
            mul=prod(factorial(j)//(factorial(j-h)*factorial(h)) for j,h in zip(u.values(),c))
            add(index[tag],k,mul)
            for (v,j),h in zip(u.items(),c):
                if j>h and (v,x) in xidx:
                    add(xidx[v,x],k,mul*(j-h)/(1+(v+2*x==n)))
    a=coo_matrix((vals,(rows,cols)),shape=(len(tags)+len(extra),len(parts))).tocsr()
    res=linprog([0]*(len(parts)-1)+[1],A_eq=a,b_eq=np.zeros(a.shape[0]),bounds=[(-1,3)]*(len(parts)-1)+[(-100,None)],method='highs-ipm')
    if not res.success: print(res.message);return
    z=res.eqlin.marginals
    print(n,minp,round((minp-.5)/n,4),g,a.shape,"cost",round(-res.fun,6),"extra",sum(abs(v)>.001 for v in z[len(tags):]),"largest",max(abs(z)),flush=True)
    if os.getenv('DETAIL'):
        for tag,v in zip(tags,z):
            if abs(v-(-1)**len(tag))>.001:print(tag,round(v,3))
        for tag,v in zip(extra,z[len(tags):]):
            if abs(v)>.001:print("mark",tag,round(v,3))
if __name__=="__main__":
    for m in sys.argv[2:]:
        for g in [0,1/6,.2,.25]:examine(int(sys.argv[1]),int(m),g)

