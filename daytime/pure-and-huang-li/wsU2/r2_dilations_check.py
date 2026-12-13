"""Individual large-integer-slope rows. Only NumPy and the Python standard library; use -I -B."""
from math import isqrt,log
import sys
import numpy as np


def prime_table(X):
    prime=np.ones(X+1,dtype=bool)
    prime[:2]=False
    for q in range(2,isqrt(X)+1):
        if prime[q]:
            prime[q*q::q]=False
    return prime


def rows(N,prime,kappas):
    a=isqrt(N-1)+1
    b=int(N**(1-min(kappas)))
    base=2*float(np.prod(1-1./(np.flatnonzero(prime[3:])+2.)**2))
    Q=np.flatnonzero(prime[:b+1])
    local=np.ones(b+1)
    z=N
    for q in Q:
        if q>2:
            local[q::q]*=(q-1)/(q-2)
        if z%q==0:
            if q>2:
                base*=(q-1)/(q-2)
            while z%q==0:
                z//=q
            local[::q]=0
    if z>1:
        base*=(z-1)/(z-2)
    C=np.zeros(b+1)
    for p in Q[:np.searchsorted(Q,1+(N-1)//a)]:
        lo=max(a,(N//2+p-1)//p)
        hi=min(b,(N-1)//p)
        if lo>hi:
            continue
        # q=N-mp, m=lo,lo+1,...,hi
        idx=np.flatnonzero(prime[N-hi*p:N-lo*p+1:p])
        C[hi-idx]+=log(p)*np.log(N-hi*p+p*idx)
    if N<=2**18:
        for m in range(a,b+1):
            z0=sum(log(p)*log(N-m*p) for p in range((N//2+m-1)//m,(N-1)//m+1)
                   if prime[p] and prime[N-m*p])
            assert abs(z0-C[m])<1e-8
    for k in kappas:
        end=int(N**(1-k))
        t=slice(a,end+1)
        m=np.arange(a,end+1)
        y=N/(2.*m)
        pred=base*local[t]*y
        E=np.sum(np.maximum(C[t]-(7/6)*pred,0))/(base*N/2)
        V=np.dot(m,(C[t]-pred)**2)/N**2
        upset=((C[t]>(7/6)*pred)&(pred>0))
        print(f"{N} k={k:.3f} M={end-a+1} E={E:.8g} V={V:.8g} "
              f"over={np.sum(upset)} of {np.sum(pred>0)}",flush=True)


if __name__=="__main__":
    top=int(sys.argv[1]) if len(sys.argv)>1 else 24
    prime=prime_table(1<<(top-1))
    for N in sorted(set([100000,1000000]+[2**j for j in range(14,top+1,2)]+[1<<top])):
        if N>2**top:
            continue
        rows(N,prime,[.375,.25,.125])
