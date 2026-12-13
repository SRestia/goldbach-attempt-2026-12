import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from math import gcd, log, exp
from random import Random

def crt():
    rng=Random(402)
    count=shared=0
    for _ in range(50000):
        a,b=rng.sample(range(2,120),2)
        d,e=rng.randrange(3,220),rng.randrange(3,220)
        g,t=gcd(d,e),gcd(a,b)
        if gcd(a,d)>1 or gcd(b,e)>1 or (a-b)%g: continue
        x,y=a//t,b//t
        s,r=d//g,e//g
        t2=t
        while gcd(t2,x)>1: t2//=gcd(t2,x)
        t1=t//t2
        k=(x-y)//g
        N=1000003
        c=-N*pow(g*r,-1,t1)%t1
        m=t1*x*r
        j1=(k*N+x*r*c)*pow(t2*y*s,-1,m)%m
        j2=-N*pow(g*s*m,-1,t2)%t2
        j=(j1*t2+j2*m)%(a*r)
        assert (N+d*j)%a==0
        v=(N+d*j)//a
        assert (a*v-N)%d==(b*v-N)%e==0
        count+=1
        shared+=int(t>1 and g>1)
    print("CRT", count,shared)

def trial(k):
    N=2**k
    A=2**(k//2-3)
    B=N//(8*A)
    Q=int(N**.505)
    z=int(exp(.35*log(N)**.8))
    prime=np.ones(N,bool)
    prime[:2]=False
    for p in range(2,1+int(N**.5)):
        if prime[p]: prime[p*p::p]=False
    primes=np.flatnonzero(prime)
    mu=np.ones(N,np.int8)
    for p in primes[primes<=N//2]:
        mu[p::p]*=-1
        if p*p<N: mu[p*p::p*p]=0
    mu[primes[primes>N//2]]=-1
    F=mu.copy()
    for p in primes[primes<=z]: F[p::p]=0
    a=np.arange(A+1,2*A,2)
    b=np.arange(B+1,2*B,2)
    r=N-a[:,None]*b
    sel=np.ix_(prime[a],prime[b])
    def short(f):
        c=np.zeros(Q+1,np.int32)
        for i in range(1,Q+1,2):
            c[i::2*i]+=int(f[i])*mu[1:Q//i+1:2]
        s=np.zeros(N,np.int32)
        for i in np.flatnonzero(c): s[i::2*i]+=c[i]
        assert (s[1:Q+1:2]==f[1:Q+1:2]).all()
        return s[r].astype(float)
    S=short(F)
    def test(name,X,S):
        T=X-S
        def K(Y):
            H=Y@Y.T
            np.fill_diagonal(H,0)
            return H
        J=K(X)
        W=K(T)
        size=len(a)*(len(a)-1)*len(b)
        def norm(H): return abs(H).sum()/size
        vals=[norm(J), norm(W),norm(J-W),X[sel].mean(),T[sel].mean()]
        print(k,A,B,Q,z,name,*(round(v,6) for v in vals))
    X=F[r].astype(float)
    test("mu",X,S)
    p=primes[primes<N//2]
    q=N-p
    pairs=prime[q]
    wt=np.log(p)
    M0=wt[pairs].sum()
    def first(c,nu): return np.dot(wt*c[p],nu[q])/M0
    rng=np.random.default_rng(402+k)
    chi=np.ones(N,np.int8)
    for i,j in zip(primes, rng.choice(np.array([-1,1],dtype=np.int8),len(primes))):
        if j==1: continue
        d=int(i)
        while d<N:
            chi[d::d]*=-1
            d*=int(i)
    def twist():
        c=1+chi
        return c,F*F-c*(F*F-F)
    c,nu=twist()
    ind=first(c,nu)
    test("half",nu[r].astype(float),short(nu))
    chi[q[pairs]]=-chi[p[pairs]]
    u,v=twist()
    assert (u[p]*u[q]*pairs==0).all() and (v[r]==nu[r]).all()
    assert (v[:Q+1]==nu[:Q+1]).all()
    print("first",k,pairs.sum(),*(round(x,6) for x in
          [first(np.ones(N,np.int8),F),ind,first(u,v)]))
    # Paired perturbation on prime r and semiprime m, zero column sums.
    rng=np.random.default_rng(8402+k)
    sig=rng.choice([-1,1],len(a))
    Delta=np.zeros_like(X)
    count=0
    for j in np.flatnonzero(prime[b]):
        rows=np.flatnonzero(prime[a]&prime[r[:,j]])
        count+=len(rows)
        i1=rows[0:len(rows)//2*2:2]
        i2=rows[1::2]
        Delta[i1,j]=(sig[i1]-sig[i2])/2
        Delta[i2,j]=-Delta[i1,j]
    assert abs(Delta.cumsum(axis=0)).max()<=1 and (Delta.sum(axis=0)==0).all()
    def score(Z):
        return abs((sig[:,None]*Z)[sel].sum())/count
    sgn=max([1,-1],key=lambda t: score(X-S+t*Delta))
    print('paired',k,count,*(round(score(W),6) for W in [X,X-S,Delta,X-S+sgn*Delta]))

if __name__=="__main__":
    crt()
    for k in [18,20,22,24]: trial(k)
