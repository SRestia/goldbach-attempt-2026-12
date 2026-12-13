"""A continuous search for large C23, with corrections for gcd(m,N)>1.

For even N=2j only odd summands matter above our lower cutoff. The j-1
entry of the convolution of two odd-index subsequences counts the pairs.
"""
import math
import json
import numpy as np
from scipy.fft import rfft,irfft
from jiu1_r2_check import factor_tables,ceil_radical


def scan(X,prime,omega,ps,local,base_lo,base_hi):
    z=ceil_radical(X,2,13)
    assert z>2
    cand=(omega[:2*X]>=2)&(omega[:2*X]<=3)
    for p in ps:
        if p>=z:
            break
        cand[p::p]=False
    correction=np.zeros(X,np.int16)
    for p in ps:
        if p>=X:
            break
        if p>=z:
            correction[p::p]+=cand[p:2*X-p:2*p]
    fp=rfft(prime[1:2*X:2],n=2*X)
    def conv(g):
        raw=irfft(g,n=2*X)[X//2-1:X-1]
        vals=np.rint(raw)
        loss=float(np.max(abs(vals-raw)))
        assert loss<1e-5
        return vals.astype(np.int32),loss
    R,er=conv(fp*fp)
    C,ec=conv(fp*rfft(cand[1::2],n=2*X))
    del fp
    C-=correction[X//2:]
    assert int(C.min())>=0
    N=np.arange(X,2*X,2,dtype=np.int32)
    scale=math.log(X)**2/(N*local[X//2:X])
    ratio=C*scale
    combined=(R+C)*scale
    def check(i):
        n=int(N[i])
        # Recompute the two raw counts independently, masking primes p|N.
        good=prime[1:n][::-1].copy()
        r=int(np.count_nonzero(prime[1:n]&good))
        m=n
        for p in ps:
            if p*p>m:
                break
            if m%p==0:
                good[n-p-1]=False
                while m%p==0:
                    m//=p
        if m>1:
            good[n-m-1]=False
        c=int(np.count_nonzero(cand[1:n]&good))
        assert int(C[i])==c and int(R[i])==r
        return dict(N=n,C23=c,R=r,correction=int(correction[n//2]),
                    C23_over_M=[float(ratio[i]/base_hi),float(ratio[i]/base_lo)],
                    sum_over_M=[float(combined[i]/base_hi),float(combined[i]/base_lo)])
    return dict(X=X,count=X//2,z=z,fft_roundoff=max(er,ec),
                upper_breaches_at_least=int((ratio>2.70*base_hi).sum()),
                upper_breaches_at_most=int((ratio>2.70*base_lo).sum()),
                lower_breaches_at_least=int((combined<2.738*base_lo).sum()),
                lower_breaches_at_most=int((combined<2.738*base_hi).sum()),
                median_C23_over_M=float(np.median(ratio)/base_lo),
                peak=check(int(np.argmax(ratio))),floor=check(int(np.argmin(combined))))


if __name__=='__main__':
    nmax=2**23
    prime,omega=factor_tables(nmax)
    ps=np.flatnonzero(prime).tolist()
    local=np.ones(nmax//2,float)
    for p in ps[1:]:
        if p>=nmax//2:
            break
        local[p::p]*=(p-1)/(p-2)
    B=2**20
    product=2*math.exp(math.fsum(math.log1p(-1/(p-1)**2) for p in ps if 2<p<=B))
    lo=product*(B-1)/B-1e-10
    hi=product+1e-10
    data=[scan(1<<k,prime,omega,ps,local,lo,hi) for k in range(10,23)]
    print(json.dumps(dict(base_product=[lo,hi],summary=data),indent=2))
