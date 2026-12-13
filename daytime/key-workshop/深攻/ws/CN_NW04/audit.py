import os
os.environ['OMP_NUM_THREADS']='1'
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
from collections import Counter,defaultdict
from math import isqrt, log, gcd, prod
from fractions import Fraction
from mpmath import iv
import numpy as np
import csv
iv.dps=36
N=100000
spf=list(range(N+1))
for p in range(2,isqrt(N)+1):
    if spf[p]==p:
        for m in range(p*p,N+1,p):
            if spf[m]==m: spf[m]=p
fac=[{},{}]
for m in range(2,N+1):
    p=spf[m]
    f=fac[m//p].copy()
    f[p]=f.get(p,0)+1
    fac.append(f)
P=[m for m in range(2,N+1) if spf[m]==m]
prime=set(P)
om=[sum(f.values()) for f in fac]
sf=[len(f)==a for f,a in zip(fac,om)]
def weights(n):
    ps=[p for p in P if p<n]
    gp=[p for p in ps if n-p in prime and 2*p<n]
    single=[p for p in ps if n-p not in prime]
    g={p:1 for p in ps}
    if n//2 in prime: g[n//2]=0
    for j,p in enumerate(gp):
        g[p]=2*(1-j%2)
        g[n-p]=2-g[p]
    u=g.copy()
    for j,p in enumerate(single):u[p]=2*(1-j%2)
    def flip(w,pairs,singles):
        return {p:2-a if 2*p!=n and (pairs if n-p in prime else singles) else a for p,a in w.items()}
    rng=np.random.default_rng(n)
    W={'true':dict.fromkeys(ps,1),'U':u,'U2':flip(u,True,False),'U3':flip(u,False,True),'U4':flip(u,True,True),'GP':g,'GP2':flip(g,True,False),'iid':dict(zip(ps,(2*rng.integers(0,2,len(ps))).tolist()))}
    for name,w in W.items():
        if name in ('true','iid'):continue
        assert all(w[p]*w.get(n-p,0)==0 for p in ps)
        assert max(abs(np.cumsum([w[p]-1 for p in ps])))<=(2 if 'U' in name else 1)
    return W
def signature(m,w):
    if any(w[p]==0 for p in fac[m]):return None
    return tuple(sorted((e,w[p]) for p,e in fac[m].items()))
def table(n,w):
    d=Counter()
    sig=[signature(m,w) for m in range(n)]
    energy=sum((int(s is not None)*prod(e+1 for e,b in s or () if b==2)-1)**2 for s in sig[1:])
    for a in range(2,n-1):
        b=n-a
        if sig[a] is None or sig[b] is None:continue
        d[tuple(sorted(sig[a]+sig[b])),om[a]%2+om[b]%2]+=1
    return energy,d
def evaltab(d,x):
    t=defaultdict(int)
    for (s,h),c in d.items():
        k=sum(e for e,w in s)
        for sign in [1,-1]:
            v=c*prod((j+w*sign*x)/(j+1) for e,w in s for j in range(e))
            t[sign]+=v
            if h==1:t['r'+str(sign)]+=2*v
            if h==0:t['s'+str(sign)]+=4*v
            if k>=4 and k%2==0 and sign==1:t['tail']+=v
    return t
def cut(n,a,b):
    z=1
    while z**b<=n**a:z+=1
    return z
def save(name,rows):
    with open(name+'.csv','w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
def val(v):
    if isinstance(v,int):return v
    assert float(v.delta)<1e-18
    return round(float(v.mid),10)
def gram(n,W,a,b,override=0):
    z=override or cut(n,a,b)
    A=[m for m in range(2,n-1) if min(spf[m],spf[n-m])>=z]
    assert all(om[m]<=2 for m in A)
    H=Counter((om[m],om[n-m]) for m in A)
    assert H[1,1]-H[2,2]==sum((-1)**(om[m]+1) for m in A)
    mixed=2*H[1,2]
    row=dict(n=n,theta=str(a)+'/'+str(b),z=z,A=len(A),PP=H[1,1],PS=H[1,2],SS=H[2,2],bias=H[1,1]-H[2,2],unit_correction=-(1+(-1)**om[n-1])*int(spf[n-1]>=z))
    for name,w in W.items():
        t=sum(w.get(m,0) for m in A)
        q=sum(w.get(m,0)**2 for m in A)
        row[name]=str(Fraction(t*t,q*len(A))) if q else 'NA'
    row.update(sel=str(Fraction(H[2,2]+H[1,2],len(A))),refl=str(Fraction(mixed,len(A))),refl_prime=str(Fraction(H[1,2],len(A))))
    return row
def audit():
    rows=[];gr=[];en=[]
    for n in (10000,50000,100000):
        W=weights(n)
        L=iv.log(n)
        B=2*iv.mpf('0.660161815846869573927812110014')*n/L**2
        for p in fac[n]:
            if p>2:B*=(p-1)/iv.mpf(p-2)
        T={name:table(n,w) for name,w in W.items()}
        en.append(dict(n=n,**{k:v[0] for k,v in T.items()}))
        print(en[-1])
        for a,b in [(1,3),(19,50),(21,50)]:
            g=gram(n,W,a,b);gr.append(g)
            print(list(g.values())[:9],{k:round(float(Fraction(g[k])),6) for k in ['true','U','GP','sel','refl','refl_prime']})
        if n==100000:gr.append(gram(n,W,1,3,46));gr.append(gram(n,W,19,50,79))
        for a in [5,10,20,50]:
            x=iv.mpf(a)/100/iv.log(L); S=B*x*x
            r=dict(n=n,R=sum(n-p in prime for p in W['true']),B=val(B),alpha=a/100,x=val(x))
            for name,(energy,d) in T.items():
                t=evaltab(d,x)
                for j,key in [(1,'p'),(-1,'m')]:
                    v=t[j]
                    assert v>0 or v<0
                    r[name+key]=val(v/S)
                if name=='true':
                    for key in ('r1','r-1','s1','s-1','tail'):
                        r[key]=val(t[key]/S)
                    assert t['r-1']<0 and t[-1]>0
                    assert t['r1']-t[1]+t[-1]>0 or t['r1']-t[1]+t[-1]<0
            rows.append(r)
            print(a,*(round(r[k],5) for k in ['truep','truem','Um','U2m','U3m','U4m','GPm','GP2m','r1','r-1','tail']))
    save('tilts',rows);save('gram',gr);save('energy',en)
if __name__=='__main__':audit()
