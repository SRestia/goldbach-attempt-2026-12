"""Exact hit frequency of the composite certificates in the median test.

Input N is even. A vertex is a prime in (sqrt(N)/2, 3*sqrt(N)/4].
An edge r,s means that N-r*s passes the small-prime and nonsquare tests.
Only the graph of proper product certificates is enumerated here.
"""
from __future__ import annotations

import argparse
from decimal import Decimal, localcontext
from fractions import Fraction
from math import isqrt, comb
import json
import numpy as np
from rough_positive import odd_primes


def graph(n):
    with localcontext() as ctx:
        ctx.prec = 50
        z = int(Decimal(n).ln().sqrt().exp())
    b = (3*isqrt(n)//4)+2
    p = odd_primes(2*(max(z,b)//2+2))
    primes = [int(i)*2+1 for i in np.flatnonzero(p)]
    vertices = [r for r in primes if n<4*r*r and 16*r*r<=9*n]
    small = [r for r in primes if r<=z and n%r]
    v = Fraction(1)
    for r in small:
        v *= Fraction(r-2,r-1)
    with localcontext() as ctx:
        ctx.prec = 50
        birthday = (2*Decimal(2).ln()*v.denominator/v.numerator).sqrt()
        k = int(birthday)
    assert n%2 == 0 and min(vertices)>z and 7*n//16>z
    # Vectorized exact integer graph, with a direct check of square roots.
    a = np.array(vertices,dtype=np.int64)
    residual = n - a[:,None]*a[None,:]
    roots = np.rint(np.sqrt(residual)).astype(np.int64)
    assert np.all((roots-1)**2<residual) and np.all((roots+1)**2>residual)
    adj = roots**2 != residual
    np.fill_diagonal(adj,False)
    for q in small:
        adj &= residual%q!=0
    return vertices,z,v,k,float(birthday),adj


def independent_count(adj,k):
    """Count independent sets. Use the exact formula for sizes <=3."""
    m = len(adj)
    deg = adj.sum(axis=1)
    e = int(sum(deg)//2)
    if k<2:
        return comb(m,k)
    if k==2:
        return comb(m,2)-e
    noedge = ~adj
    np.fill_diagonal(noedge,False)
    higher = [int.from_bytes(np.packbits(v,bitorder="little").tobytes(),"little")
              & (-1 << (i+1)) for i,v in enumerate(noedge)]
    def rec(need,bits):
        if need==1:
            return bits.bit_count()
        c=0
        while bits.bit_count()>=need:
            a = bits & -bits
            bits -= a
            c += rec(need-1,bits & higher[a.bit_length()-1])
        return c
    return rec(k,(1<<m)-1)


def run(n):
    vs,z,v,k,b,adj = graph(n)
    m = len(vs)
    assert m>=k
    misses = independent_count(adj,k)
    allsets = comb(m,k)
    hits = allsets-misses
    return dict(N=n,z=z,M=m,V=str(v),birthday=b,k=k,
                edges=int(adj.sum()//2),edge_density=adj.sum().item()/(m*(m-1)),
                min_degree=int(adj.sum(axis=1).min()),max_degree=int(adj.sum(axis=1).max()),
                samples=allsets,proper_hits=hits,proper_rate=hits/allsets,
                fewer_than_half=bool(2*hits<allsets))


if __name__ == "__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("centers",nargs="*",type=int,default=[15850]+[1<<i for i in (20,22,24,26,28,30,32,34)])
    ns=ap.parse_args().centers
    print(json.dumps([run(n) for n in ns],indent=2))
