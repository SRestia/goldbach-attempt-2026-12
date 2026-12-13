"""Independent small-sample cross-checks via dense prime-stride products."""
import os
os.environ['OMP_NUM_THREADS']='1'
import math as m
import csv
import numpy as np
from experiment import sample, names

def verify(N):
    # Different sieve, including even n, no use of pair symmetry.
    assert N<10**8
    idx=np.arange(N)
    unit=(np.gcd(idx,N)==1)&(idx>=2)&(idx<=N-2)
    factors=np.zeros(N,np.int8)
    mu=np.ones(N,np.int8)
    li=np.ones(N,np.int8)
    rough=np.ones(N,bool)
    lp=np.zeros(N)
    L=m.log(N)
    A=np.ones((2,N))
    v=1.
    for p in range(2,N):
        if factors[p]: continue
        lp[p]=m.log(p)
        factors[p::p]+=1
        mu[p::p]*=-1
        mu[p*p::p*p]=0
        q=p
        while q<N:
            li[q::q]*=-1
            q*=p
        if p<=m.exp(m.sqrt(L)):
            v*=1-1/p
            rough[p::p]=False
        for j,u in enumerate((.25,.79)): A[j,p::p]*=1-p**(-u/L)
    S,out=sample(N,block=317)
    rng=np.random.RandomState(20261212+N)
    ii=np.where(unit & (idx<N//2))[0]
    ir=np.stack((ii,N-ii),axis=1)
    flags=lp[ir]>0
    rand=np.ones(N)
    rand[ir[flags]]=rng.randint(2,size=int(flags.sum()))*2
    U=rand.copy()
    pair=ii[flags.all(axis=1)]
    U[N-pair]=2-U[pair]
    assert np.all(U[pair]*U[N-pair]==0)
    left=idx[unit]
    right=N-left
    lo=np.minimum(left,right)
    hi=N-lo
    ha=rough[lo]/v*(1+mu[hi]*rough[hi])
    assert np.all(ha[lp[hi]>0]==0)
    for j,u in enumerate((.25,.79)):
        x=A[j]*L/u
        X,Y=x[left],x[right]
        vals=[(X,Y),(X*U[left],Y*U[right]),(X*(1+li[left]),Y*(1+li[right])),
              (ha,x[hi]),(X*rand[left],Y*rand[right])]
        a=[np.sum((l-1)*(r-1)) for l,r in vals]+[np.sum(l*r) for l,r in vals]
        a.extend([np.sum(lp[left]*lp[right]),np.sum(X*Y*(lp[left]*lp[right]>0)),
                  np.sum(X*Y*(factors[left]+factors[right]==3)),np.sum(X+Y),
                  len(left),np.sum((X-1)**2)])
        err=max(abs(np.array(a)/(N*S)-out[j]))
        print('crosscheck',N,u,err)
        assert err<1e-10
        if N==2**20:
            with open('samples.csv') as f:
                row=list(csv.DictReader(f))[j]
                assert max(abs(float(row[k])-out[j,i]) for i,k in enumerate(names))<1e-10

if __name__=='__main__':
    for n in (30030,2**20): verify(n)
    a,d=.25,.79
    f=lambda x:-m.expm1(-a*x)/-m.expm1(-d*x)
    rho=(d/a)**2*f(1)*f(.5)**2
    print('rho',rho)
    with open('samples.csv') as h:
        rows=list(csv.DictReader(h))
    for r,s in zip(rows[::2],rows[1::2]):
        def two(k):
            return '/'.join(f'{float(x[k]):.4f}' for x in (r,s))
        def diff(k):
            return float(r[k])-rho*float(s[k])
        print('|'+r['N']+'|'+'|'.join(two(k) for k in names[:6])+f"|{float(r['Q0pp']):.4f}|{diff('Q'):.4f}|")
        print('D*,U*,lambda*,HA*,rand*,PP*,Q3*',*[round(diff(k),6) for k in ['Q','QU','Qlambda','QHA2','Qrand','Qpp','Q3']])
