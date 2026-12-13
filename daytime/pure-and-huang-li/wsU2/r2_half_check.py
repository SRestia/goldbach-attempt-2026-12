"""Checks on r2_half.md. Exact integer ratios for signs, floating point magnitudes."""
from math import factorial, isqrt, log, pi
import numpy as np


def factors(n):
    a = np.arange(n+1,dtype=np.int32)
    for p in range(2,isqrt(n)+1):
        if a[p] == p:
            row = a[p*p::p]
            np.minimum(row,p,out=row)
    return a,np.flatnonzero(a[2:]==np.arange(2,n+1))+2


def squarefree(n,small):
    s = []
    while n>1:
        p = int(small[n])
        n //= p
        if n%p==0:
            return None
        s.append(p)
    return s


def ratio(n,ps):
    # W(n) = log(A/B); no floating arithmetic is needed to determine its sign.
    div = [1]
    for p in ps:
        div += [-p*d for d in div if (p*d)**2 < n]
    A = B = 1
    for d in div:
        if d>0:
            A *= n
            B *= d*d
        else:
            A *= d*d
            B *= n
    if len(ps)==1:
        assert A==n*B
    elif len(ps)==2:
        assert A==ps[0]**2*B
    elif len(ps)%2:
        assert A==B
    elif len(ps)==4:
        assert A<=B
    return A,B,div


def check(N,small,primes,c2):
    S = 2*c2
    n = N
    while n>1:
        p = int(small[n])
        if p!=2:
            S *= (p-1)/(p-2)
        while n%p==0:
            n //= p
    sums = np.zeros(12)
    shifts = (.02, .125, .25)
    corr = [0.]*len(shifts)
    squared = odd = 0
    hi = [0,0,0]
    sample = None
    for q in primes[:np.searchsorted(primes,N//2,side="right")]:
        q = int(q)
        n = N-q
        ps = squarefree(n,small)
        if ps is None:
            squared += 1
            continue
        k = len(ps)
        A,B,div = ratio(n,ps)
        logn = log(n)
        logq_mu = (-1)**k * log(q)
        for d in div:
            t = logn-log(d*d)
            for j,u in enumerate(shifts):
                if t > u*logn:
                    corr[j] += (1 if d>0 else -1)*logq_mu*(t-u*logn)
        if k>1 and k%2:
            odd += 1
        if k>=6 and k%2==0:
            hi[1+(A>B)-(A<B)] += 1
            if A>B and not sample:
                sample = (q,n,ps)
        sums[k] += (log(A)-log(B))*log(q)
    sums /= N*S
    print(f"{N} {sums.sum():.8g} {sums[1]:.8g} {sums[2]:.8g} "
          f"{sums[4]:.8g} {sums[6:].sum():.8g} odd={odd} non_sqfree={squared} "
          f"hi[-,0,+]={hi} positive_sample={sample}",flush=True)
    print("Normalized C at 0, .02, .125, .25:",
          np.round([sums.sum()-2*sums[1],*(v/(N*S) for v in corr)], 9))


def calibration():
    steps = 100000
    h = pi/(2*steps)
    v = (np.arange(steps)+.5)*h
    for r in range(1,9):
        k = 2*r
        beta = ((-1)**(r+1) * h/(2*pi*factorial(k)) *
                np.sum((2*v)**k/np.sin(v)**2))
        print(k,"beta",round(beta,12))
    print("tail bound at k=600",8*60000*600/(1.05**600))


if __name__ == "__main__":
    calibration()
    centers = [100000,1000000,2**20,4000000,2**22,2**23,2**24]
    table,p = factors(max(centers))
    C2 = np.prod(1-1./(p[1:]-1)**2)
    print("N total/(NS) Ghalf/(NS) B2/(NS) B4/(NS) B6plus/(NS)")
    for x in centers:
        check(x,table,p,C2)
