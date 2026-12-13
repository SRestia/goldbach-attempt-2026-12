"""Least-prime-factor intervals on the reflected prime sequence.

Only prime-composite records enter A, B, C.  We count a prime partner
separately for validating the inequalities.  Bucket boundaries use the
actual local products so that small primes are split without rounding.
"""
from __future__ import annotations
import argparse
import json
import random
from math import isqrt, prod
import numpy as np


def odd_primes(x):
    # index i represents 2*i+1, with x even
    s = np.ones(x//2, dtype=np.bool_)
    s[0] = False
    for p in range(3,isqrt(x)+1,2):
        if s[p//2]:
            s[p*p//2::p] = False
    return s


def counts(n, prime):
    assert n%2 == 0 and n >= 10
    root = isqrt(n)
    # m=N-p is odd, p>sqrt(N), m>=3
    seq = prime[n//2-1::-1].copy()
    seq[0] = False
    seq[(n-root)//2:] = False
    X = int(np.count_nonzero(seq))
    hits = []
    for r in range(3,root+1,2):
        if not prime[r//2] or n%r == 0:
            continue
        progression = seq[3*r//2::r]
        nr = int(np.count_nonzero(progression))
        # repr. m=r is prime and never enters a composite bucket
        hits.append((r,nr))
        progression[:] = False
    pp = int(np.count_nonzero(seq))
    assert X == pp+sum(c for _,c in hits)
    assert all(prime[j] for j in np.flatnonzero(seq))
    return X, pp, hits


def measure(n,prime,cut1=5.,cut2=10.,ratio=1.15):
    X,R,hits = counts(n,prime)
    v = prod((r-2)/(r-1) for r,c in hits)
    unit = X*v/2
    umax = 2/v
    bins = [0.,0.,0.]
    edges = [2.,cut1,cut2,umax]
    lo = 2.
    for r,c in reversed(hits):
        hi = lo*(r-1)/(r-2)
        for i in range(3):
            bins[i]+=c*max(0.,min(hi,edges[i+1])-max(lo,edges[i]))/(hi-lo)
        lo = hi
    assert abs(lo-umax)<1e-8
    x = dict(N=n, prime_rows=X, pairs=R, unit=unit, umax=umax)
    if umax<=cut2:
        return x
    assert abs(sum(bins)+R-X) < 1.e-5
    d = [bins[i]/(edges[i+1]-edges[i]) for i in range(3)]
    x.update(shells=bins,density_over_unit=[z/unit for z in d],
             ratios=[d[0]/d[1],d[1]/d[2]],
             rough_over_unit=(X-bins[-1])/unit,
             lower_if_ratios=(X-bins[-1]-((cut1-2)*ratio+cut2-cut1)*ratio*d[-1])/unit)
    return x


if __name__ == "__main__":
    ap=argparse.ArgumentParser()
    rng=random.Random(123456)
    sample=sorted(set([1<<i for i in range(16,28)]
                      +[rng.randrange(15000000,45000000,2) for _ in range(80)]
                      +[40320000,40000000,41735438]))
    ap.add_argument("centers",nargs="*",type=int,default=sample)
    args=ap.parse_args()
    p=odd_primes(max(args.centers))
    print(json.dumps([measure(n,p) for n in args.centers],indent=2))
