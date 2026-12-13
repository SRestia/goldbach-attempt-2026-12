"""All d and both dyadic sides. Finite case Y<z so beta(c)=-1 on rough c>1."""
import math
import csv
import numpy as np
from probe import i,mu,spf,w,chi,pr,rough,V
def cutoff(d,r):
    t=.5-math.log(d)/np.log(r)
    x=np.clip(t/.05-1,1.e-6,1-1.e-6)
    return t/(1+np.exp(np.clip(1/x-1/(1-x),-700,700)))
def run(n,models=False):
    L=math.log(n)
    z=int(math.exp(.35*L**.8))
    w0=int(L*L)
    assert n**.0125<z
    q=n
    M=.6601618158468696*n/L
    while q>1:
        p=int(spf[q])
        if p>2: M*=(p-1)/(p-2)
        while q%p==0: q//=p
    ds=i[1:int(n**.45)+1]
    ds=ds[rough(ds,z)&(mu[ds]!=0)]
    H=np.zeros(n+1)
    B=I=T=budget=0.
    m=i[:n+1]
    W=w[:n+1]
    C=rough(m,w0)/V(w0)
    sources=[W]
    if models:
        rng=np.random.default_rng(n)
        bits=rng.integers(0,2,n+1)
        sources.extend([W*(~pr[n-m]),W*2*bits,W*(1+chi[n-m]*(~pr[n-m]))])
    X=np.zeros(len(sources))
    for dd in ds:
        d=int(dd)
        r=i[(n//(2*d)+1)*d:n:d]
        r=r[(spf[r]>z)&(mu[r]!=0)]
        f=cutoff(d,r)
        H[r]+=mu[d]*f
        I-=np.sum((W[n-r]-C[n-r])*f)
        v=i[z+1:n//(d*(z+1))+1]
        v=v[(spf[v]>z)&(mu[v]!=0)]
        if not len(v): continue
        k=np.floor(np.log2(v)).astype(int)
        blocks=[v[k==j] for j in np.unique(k)]
        for a in blocks:
            for c in blocks:
                if d*int(a[0])*int(c[0])>=n or d*int(a[-1])*int(c[-1])<=n//2: continue
                r=d*a[:,None]*c
                r=np.where((r>n//2)&(r<n),r,0)
                ok=mu[r]!=0
                F=cutoff(d,np.where(ok,r,n))*ok
                for j,Wj in enumerate(sources):
                    K=F*(Wj[n-r]-C[n-r])
                    if j==0: T-=np.sum(K*mu[a,None])
                    G=K@K.T if len(a)<=len(c) else K.T@K
                    X[j]+=np.sum(G**2)**.25*math.sqrt(K.size)
    B=np.sum(W[::-1]*H*mu[:n+1])
    Z=np.sum(C[::-1]*H*mu[:n+1])
    assert abs(B-Z-I-T)<1.e-6 and abs(T)<=X[0]+1.e-6
    return [n,z,w0,*list(np.array([B,Z,I,T,*X])/M)]
rows=[run(n) for n in range(100000,1000001,5000)]
with open('budget.csv','w',newline='') as f:
    t=csv.writer(f)
    t.writerow('N z w0 B_over_M center_over_M I_over_M II_over_M X_over_M'.split())
    t.writerows(rows)
print('N z w0 B center I II X X_V X_half X_mult (all sums / M)')
for n in sorted(set([100000,1000000,1042136]+[max(rows,key=lambda row:row[k])[0] for k in [3,6,7]]+[min(rows,key=lambda row:row[7])[0]])):
    print(*run(n,True))
print('extrema over grid',np.min(rows,0),np.max(rows,0))
