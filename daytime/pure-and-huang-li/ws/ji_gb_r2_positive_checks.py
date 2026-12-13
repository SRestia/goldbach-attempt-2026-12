"""Exact finite model of ji_gb_r2_positive.md with a linear taper.

All exponent thresholds are compared by integer powers.  The slope in
the divisor cutoff uses floor(1024*log2(d)); this is a finite diagnostic,
not the smooth weights of the asymptotic theorem.
"""
from math import isqrt
from pathlib import Path
import json
import numpy as np
from ji_gb_r2_checks import tables
from ji_gb_r2_balanced_checks import factors


def ipow(n,num,den):
    low,high=1,n+1
    x=n**num
    while high-low>1:
        mid=(low+high)//2
        if mid**den<=x:
            low=mid
        else:
            high=mid
    return low


def case(N,tbl,lo,hi):
    prime,sig,mu,omega,_,_=tbl
    low=ipow(N,29,200)
    high=ipow(N,11,50)
    V=ipow(N,91,200)
    W=ipow(N,12,25)
    assert high**2<V<W<isqrt(N)
    ell=lambda n:(int(n)**1024).bit_length()-1
    den=ell(W)-ell(V)
    k=np.zeros(N,dtype=np.int64)
    kr=np.zeros_like(k)
    rad=np.ones_like(k)
    cnt=np.zeros_like(k)
    ps=np.flatnonzero(prime[:N])
    pool=[int(p) for p in ps if low<p<=high and N%p!=0]
    for p in pool:
        cnt[p::p]+=1
    for p in ps:
        rad[p::p]*=p
    f=np.zeros(N+1,dtype=np.int64)
    for d in range(1,W+1):
        f[d]=min(den,ell(W)-ell(d))
        k[d::d]+=int(mu[d])*f[d]
    assert k[1]==den and np.all(k[2:V+1]==0)
    # Check the reflected divisor formula independently, using the
    # squarefree divisors of rad(n), including on prime powers.
    for d in range(1,N):
        if mu[d]:
            kr[d::d]+=int(mu[d])*f[rad[d::d]//d]
    odd=omega[:N]%2==1
    assert np.array_equal(k-kr,2*k*odd)
    a=np.arange(1,N)
    b=N-a
    G=cnt[b]*(cnt[b]-1)//2
    assert int(G.max())*int(abs(k).max())*N<2**63
    print("parameters N,V,W,logDen,pool",N,V,W,den,pool)
    if N==1048576:
        item=json.loads(Path("ji_gb_certificates.json").read_text(encoding="utf-8"))["upper_primes"]
        w=np.ones(N+1,dtype=np.int64)*int(item["denominator"])
        w[ps[ps>N//2]]=item["numerators_in_prime_order"]
        assert np.count_nonzero(prime[a]&prime[b]&(w[a]!=0)&(w[b]!=0))==0
    for z in [2,3,5,7]:
        if z>=min(pool,default=0): continue
        keep=((lo[a]>z)&(lo[b]>z)&(mu[a]!=0)&(mu[b]!=0)&
              (np.gcd(a,N)==1)&(a>W)&(b>high**2)&(G>0))
        comp=keep&odd[a]&(omega[a]>=3)
        pos=comp&(k[a]<0)
        neg=comp&(k[a]>0)
        main=int(G[keep&prime[a]].sum())
        val=G*k[a]
        plus=-int(val[pos].sum())
        minus=int(val[neg].sum())
        pp=den*main
        assert plus-minus==pp-int(val[keep&odd[a]].sum())
        assert np.all(hi[a[pos]]*np.int64(V)<=N)
        assert np.all(omega[b[pos]]>=3)
        if N==1048576:
            assert np.all(w[a[comp]]==item["denominator"])
            assert np.all(w[b[comp]]==item["denominator"])
        print("test",N,z,"signed,plus,minus,P*G (scaled)",plus-minus,plus,minus,pp,
              "counts",int(pos.sum()),int(neg.sum()),"of which 3 vs 3",
              int((pos&(omega[a]==3)&(omega[b]==3)).sum()))


def main():
    limit=2000000
    tbl=tables(limit)
    lo,hi=factors(limit,tbl[0])
    for n in [65536,262144,1048576,1201200,2000000]:
        case(n,tbl,lo,hi)
    print("Odd projection checks passed.")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required.")
    main()
