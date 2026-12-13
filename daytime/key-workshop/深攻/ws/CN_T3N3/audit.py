"""CN_T3N3. Run with D:/anaconda/python.exe -B audit.py. No input files."""
import os
for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from math import log,exp,sqrt,prod
from collections import Counter
K=500000
pr=np.ones(K+1,bool)
pr[:2]=False
for p in range(2, int(sqrt(K))+1):
    if pr[p]: pr[p*p::p]=False
P=np.flatnonzero(pr)
mu=np.ones(K+1,dtype=np.int64)
lam=mu.copy()
Lambda=np.zeros(K+1)
for p0 in P:
    p=int(p0)
    mu[p::p]*=-1
    if p*p<=K: mu[p*p::p*p]=0
    b=p
    while b<=K:
        Lambda[b]=log(p)
        lam[b::b]*=-1
        b*=p
mu[0]=lam[0]=0
assert np.all(mu==mu**2*lam) and mu[6]==1 and mu[30]==-1
def rough(z):
    R=np.ones(K+1,dtype=np.int64)
    R[0]=0
    for p in P[P<=z]: R[p::p]=0
    return R
def c4(a):
    a=a.astype(np.int64)
    sq=a*a
    full=((a.T@a)**2).sum()
    diag=(sq.sum(0)**2).sum()+(sq.sum(1)**2).sum()-(sq*sq).sum()
    # Independent enumeration by pairs of distinct rows, no Gram diagonal convention.
    cross=0
    for i in range(len(a)-1):
        t=a[i]*a[i+1:]
        cross+=2*int(((t.sum(axis=1)**2)-(t*t).sum(axis=1)).sum())
    assert cross==full-diag
    return int(full-diag),int(full)
def energy(x):
    # Verify by counting all ordered sums over integers.
    count=np.bincount((x[:,None]+x).ravel())
    return int(count@count),int(np.count_nonzero(count))
seed=20261212
def boxes(n,z,l,h):
    u=np.arange(l,h)
    m=u[:,None]*u
    r=n-m
    assert m.max()<n//2
    R=rough(z)[r]
    den,full=c4(R)
    rng=np.random.default_rng(seed)
    a=rng.choice([-1,1],n+1)
    chi=lambda p: np.where(r%p==0,0,np.where(np.isin(r%p,np.arange(1,p)**2%p),1,-1))
    print("box",n,z,l,h,"den",den,full)
    shadow=np.where(pr[r]|pr[m],mu[r],mu[r]**2*lam[m])
    for title,b in [('mu',mu[r]),('random',a[r]),('1',1),('chi5',chi(5)),('chi7',chi(7)),('shadow',shadow)]:
        num,f=c4(b*R)
        print(title,num,round(num/den,9),f,round(f/full,9))
    assert np.all(~pr[m])
    for sign in [1,-1]:
        x=np.flatnonzero((rough(z)[:n]*mu[:n]==sign)&pr[n:0:-1]&(np.arange(n)>n//2))
        E,s=energy(x)
        print('A',sign,len(x),E,s,E*(n//2)/len(x)**4,s/len(x))
def products(n,z):
    x=np.flatnonzero((rough(z)[:n]==1)&pr[n:0:-1]&(np.arange(n)>n//2))
    for y in (x,x[mu[x]!=0]):
        cnt=Counter(int(s)*int(t) for s in y for t in y)
        diag=2*len(y)**2-len(y)
        non=sum(k*k for k in cnt.values())-diag
        print("product",n,z,len(y),non,diag,non/diag)
def vaughan(n,z):
    L=log(n)
    M=2*.6601618158468696*prod((p-1)/(p-2) for p in P[(P>2)&(P<=n)] if n%p==0)*n/(2*L)
    m=np.arange(1,n//2)
    r=n-m
    R=rough(z)
    F=mu[r]*R[r]*.5
    w=pr[m]*np.log(m)
    T=int(n**.2)
    assert T**5<=n<(T+1)**5
    I=Lambda[:n//2].copy()
    I[T+1:]=0
    alpha=np.zeros(n//2,dtype=np.int64)
    for d in range(1,T+1):
        alpha[d::d]+=mu[d]
        I[d::d]+=mu[d]*np.log(m[d-1::d]//d)
        for b in range(1,T+1): I[d*b::d*b]-=mu[d]*Lambda[b]
    II=np.zeros_like(I)
    for u in range(T+1,len(m)//(T+1)+1):
        II[u*(T+1)::u]-=alpha[u]*Lambda[T+1:len(m)//u+1]
    err=np.max(np.abs(I[1:]+II[1:]-Lambda[m]))
    assert err<1e-12
    V=prod(1-1/p for p in P[P<=z])
    rng=np.random.default_rng(seed)
    half=2*rng.integers(0,2,len(m))
    # Orient every unordered prime pair, choose non-pair prime vertices independently.
    U=np.zeros(n,dtype=int)
    U[m]=2*rng.integers(0,2,len(m))*pr[m]
    U[r]=pr[r]*np.where(pr[m],2-U[m],2*rng.integers(0,2,len(m)))
    assert np.all(U[m]*U[r]==0)
    f=lambda a: float(a@F/M)
    print("Vaughan",n,z,"M",M,"T",T,"z0",exp(.35*L**.8),"zHA",exp(sqrt(L)),"err",err)
    print("true,Lambda,I,II,powers",f(w),f(Lambda[m]),f(I[1:]),f(II[1:]),f(Lambda[m]-w))
    # Exact integer coefficients for every occurrence of log(p), b=p**k | m.
    # log=1*Lambda. For b<=T only the small standalone Lambda survives.
    # For b>T the two coefficients are alpha[u] and -alpha[u]*1(u>T).
    assert np.array_equal(alpha[1:T+1],np.r_[1,np.zeros(T-1,dtype=int)])
    check=np.zeros(2)
    for b in np.flatnonzero(Lambda[:n//2]):
        if b<=T:
            check[0]+=Lambda[b]*F[b-1]
        else:
            i=alpha[1:1+len(m)//b]
            j=-i.copy()
            j[:T]=0
            assert i[0]+j[0]==1 and np.all(i[1:]+j[1:]==0)
            v=(F[b-1::b]*2).astype(np.int64)
            check+=Lambda[b]*np.array([i@v,j@v])*.5
    assert np.max(abs(check/M-[f(I[1:]),f(II[1:])]))<1e-12
    print("via prime powers",check/M)
    print("HA_same,reflect_w,reflect_flat,1+lambda,U,half,deleteV,P/M",
          f(R[m]*(1+mu[r]*R[r])/V),f(w*(1-lam[m]*lam[r])),f(1-lam[m]*lam[r]),
          f(1+lam[m]),f(w*U[m]),f(w*half),f(w*(~pr[r])),w@pr[r]/M)
    for t in [exp(sqrt(L)),exp(.35*L**.8)]:
        S=rough(t)
        print("HA threshold",t,f(S[m]*(1+mu[r]*S[r])/prod(1-1/p for p in P[P<=t])))
for n,z,l,h in [(200000,19,180,300),(500000,23,300,480)]:
    boxes(n,z,l,h)
products(100000,17)
for n,z in [(200000,13),(200000,19),(500000,23),(200000,exp(.35*log(200000)**.8))]:
    vaughan(n,z)
