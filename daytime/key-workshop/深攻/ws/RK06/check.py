"""Run with D:/anaconda/python.exe -B check.py. No data files needed."""
import os
for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"
from collections import Counter
from math import log, fsum
import numpy as np


def inputs(n):
    prime = np.ones(n, dtype=bool)
    prime[:2] = False
    mu = np.ones(n, dtype=np.int8)
    mu[0] = 0
    w = np.zeros(n)
    for p in range(2, n):
        if prime[p]:
            prime[p+p::p] = False
            mu[p::p] *= -1
            mu[p*p::p*p] = 0
            w[p] = log(p)
    return prime, mu, w


def cutoff(n, a, b):
    # Certify the floor even when floating-point rounding is ambiguous.
    z = int(n**(a/b))
    y = n**a
    assert z**b <= y < (z+1)**b
    return z


def coeffs(n, mu, w, rho, R, D):
    c = mu * (rho - np.log(np.arange(n).clip(min=1)))
    W = w.copy()
    W[1] = rho
    for p in np.flatnonzero(w[:int(n**.5)+1]):
        m = int(p)**2
        while m < n:
            W[m] = w[p]
            m *= int(p)
    F = np.zeros(n)
    mid = np.zeros(n)
    for d in range(1,D+1):
        v = F if d <= R else mid
        v[d::d] += c[d]
    return c, W, F, mid


def conv(u,v,k):
    n=len(u)
    return float(np.dot(u[n-k:0:-k],v[1:(n-1)//k+1]))


def row(c,j,D,R):
    n=len(c)
    top=(n-D-1)//j
    return float(np.dot(c[n-j*(R+1):D:-j], c[R+1:top+1]))


def check_edges(n,k,prime,mu,w,D,R):
    # x=10N/11. Only include q=N mod 5, so neither vertex is paired at N.
    edges=[]
    counts=Counter()
    for q in range(n%5, n//k+1, 5):
        p=n-k*q
        if not (80*n < 220*p < 90*n and 130*n < 220*k*q < 140*n):
            continue
        if not (prime[p] and prime[q]):
            continue
        assert q>D and p>D and not prime[n-p] and not prime[n-q]
        edges.append((p,q))
        # Direct expansion of the two increments mu * delta, including self terms.
        got=Counter()
        for u in (p,q):
            for v in (p,q):
                for a in range(1,n//u+1):
                    for s in range(1,n//(u*a)+1):
                        left=n-a*s*u
                        if left<=0 or left%v: continue
                        for b in range(1,left//v+1):
                            if left%(b*v): continue
                            t=left//(b*v)
                            assert u!=v and s*u>D and t*v>R
                            got[a,b]+=int(mu[s])*int(mu[t])
        pred=Counter()
        for j in range(1,k+1):
            if k%j==0:
                pred[1,j]+=int(mu[k//j])
                pred[j,1]+=int(mu[k//j])
        assert dict(got)==dict(pred) and sum(got.values())==0
        counts.update(got)
    assert len({u for e in edges for u in e})==2*len(edges)>0
    return edges, fsum(w[p]*w[q] for p,q in edges)/(4*n), sorted(counts.items())


def run(n):
    prime,mu,w=inputs(n)
    rho=.499*log(n)
    R,D=cutoff(n,499,1000),cutoff(n,251,500)
    c,W,F,mid=coeffs(n,mu,w,rho,R,D)
    print("N,R,D",n,R,D)
    for k in (9,15):
        edges,step,cert=check_edges(n,k,prime,mu,w,D,R)
        print("k,J,A/(4N),integer coefficients",k,len(edges),f"{step:.9f}",cert)
    print("truth: j, T(1,j)/N, S_j/N, prime G_j/N")
    P=W-F
    for j in (1,3,9,15):
        sj=conv(P,P,j)-conv(mid,mid,j)
        assert abs(sj-(conv(W,W,j)-conv(W,F,j)-conv(F,W,j)+conv(F,F,j)-conv(mid,mid,j)))<1e-7*n
        print(j, "%.9f %.9f %.9f"%(row(c,j,D,R)/n,sj/n,conv(w,w,j)/n))
    print("control: R/N (prime), S_1/N, T11/N")
    print("true %.9f %.9f %.9f"%(conv(w,w,1)/n,(conv(P,P,1)-conv(mid,mid,1))/n,row(c,1,D,R)/n))
    rng=np.random.default_rng(n)
    ps=np.flatnonzero(prime)
    big=ps[ps>D]
    sign=np.zeros(n,dtype=np.int8)
    sign[big]=2*rng.integers(2,size=len(big),dtype=np.int8)-1
    for mode in ("independent","oriented"):
        if mode=="oriented":
            large=big[(2*big>=n)&prime[n-big]]
            sign[large]=np.where((2*large==n)|(n-large<=D),-1,-sign[n-large])
        delta=w*sign
        new=w+delta
        if mode=="oriented":
            assert not np.any((new[1:]>0)&(new[:0:-1]>0))
        Pnew=P+delta
        cc=c+delta
        for p in big[big<=n//2]:
            cc[2*p::p]+=delta[p]*mu[2:(n-1)//p+1]
        print(mode,"%.9f %.9f %.9f"%(conv(new,new,1)/n,(conv(Pnew,Pnew,1)-conv(mid,mid,1))/n,row(cc,1,D,R)/n))
        if mode=="independent":
            rest=[row(cc,j,D,R) for j in (3,9,15)]
        else:
            assert rest==[row(cc,j,D,R) for j in (3,9,15)]
    if n<300000:
        # Recover the sum over every row by lifting the long divisors independently.
        lo,hi=np.zeros(n),np.zeros(n)
        for a in range(1,n//(R+1)+1):
            m=(n-1)//a
            lo[a*(R+1)::a]+=c[R+1:m+1]
            hi[a*(D+1)::a]+=c[D+1:m+1]
        assert np.max(abs(lo-P))<1e-9 and np.max(abs(hi+mid-P))<1e-9
        for j in (1,3,9,15):
            assert abs(conv(hi,lo,j)+conv(mid,hi,j)-conv(P,P,j)+conv(mid,mid,j))<1e-8*n
    print("checks passed")


if __name__=="__main__":
    for target in (200006,2000006,4000006):
        run(target)
