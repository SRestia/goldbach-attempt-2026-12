"""Exact finite-difference checks. Also tabulate diagnostics for the real logarithmic weights."""
from collections import Counter
from math import log, isqrt, prod
import argparse

def partitions(total, min_part=1):
    yield (total,)
    for t in range(min_part, total//2+1):
        for rest in partitions(total-t, t):
            yield (t,)+rest

def evaluate(parts):
    # coefficients of prod(1-x**a), including repeated a, exactly over the integers
    s=sum(parts)
    v=[0]*(s+1)
    v[0]=1
    m=0
    for p in parts:
        for j in range(m,-1,-1):
            v[j+p]-=v[j]
        m+=p
    f=g=0
    for j,c in enumerate(v):
        if 2*j>=s: break
        u=s-2*j
        f+=c*u
        g+=c*(2*u*u*s*s-u**4)
    return f,g

def exact(bound=36):
    counts=Counter()
    first={}
    for t in range(2,bound+1):
        for parts in partitions(t):
            j=len(parts)
            f,g=evaluate(parts)
            if j==1:
                assert f==t and g==t**4
            elif j%2:
                assert f==0
            elif j==2:
                assert f==2*parts[0] and g==16*prod(parts)**2
            elif j==4:
                assert g==-192*prod(parts)
            else:
                assert g==0
            sign=lambda x:(x>0)-(x<0)
            key=(j,sign(f),sign(g))
            counts[key]+=1
            first.setdefault(key,parts)
    print("Checked integer partitions, sums 2 to", bound,"total",sum(counts.values()))
    for k in sorted(first):
        if k[0]<=8:
            print("omega/signs",k,"count",counts[k],"example",first[k])

def diagnostics(N):
    import numpy as np
    n=np.arange(N,dtype=np.int32)
    mu=np.ones(N,dtype=np.int8)
    special=np.ones(N,dtype=np.bool_)
    special[:2]=False
    omega=np.zeros(N,dtype=np.int8)
    for p in range(2,N):
        if special[p]:
            special[2*p::p]=False
            mu[p::p]*=-1
            omega[p::p]+=1
            if p*p<N: mu[p*p::p*p]=0
    ell=np.log(np.maximum(n,1))
    PP=ell*special
    F=np.zeros_like(ell)
    G=np.zeros_like(ell)
    for d in range(1,isqrt(N-1)+1):
        if not mu[d]: continue
        idx=slice(d*d+d,N,d)
        u=ell[idx]-2*ell[d]
        F[idx]+=mu[d]*u
        G[idx]+=mu[d]*u**2*(2-(u/ell[idx])**2)/ell[idx]
    F-=PP
    G-=PP
    assert mu[6]==1 and mu[12]==0 and mu[30]==-1 and mu[49]==0 and abs(F[6]-2*log(2))<1e-12
    sf=(mu!=0)&(n>1)
    assert np.max(np.abs(F[sf&(omega%2==1)]),initial=0)<1e-9
    assert np.max(np.abs(G[sf&(omega>=6)&(omega%2==0)]),initial=0)<1e-9
    if np.any(sf&(omega==2)):
        assert np.min(G[sf&(omega==2)])>-1e-9
    if np.any(sf&(omega==4)):
        assert np.max(G[sf&(omega==4)])<1e-9
    S=1.320323631693739
    for p in range(3,N,2):
        if special[p] and N%p==0: S*=(p-1)/(p-2)
    norm=N*S
    def rev(x): return x[:0:-1]
    kr=sf[1:]&rev(sf)&(np.gcd(n[1:],N)==1)
    def pair(x,y): return np.sum(x[1:]*rev(y)*kr)/norm
    print("N",N, "S",round(S,6),"normalized using coprime squarefree pairs")
    print("PP UP UG",pair(PP,PP),pair(F,PP),pair(F,G))
    for om in [2,4,6,8]:
        u=F*(omega==om)
        print("U-layer",om,"P",pair(u,PP),"G2,3,4,5,7",*[round(pair(u,G*(omega==j)),6) for j in (2,3,4,5,7)])

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("N",nargs="*",type=int)
    args=p.parse_args()
    exact()
    for N in args.N:
        diagnostics(N)

