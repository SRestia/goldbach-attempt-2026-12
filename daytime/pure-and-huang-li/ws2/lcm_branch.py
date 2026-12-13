"""All auxiliary primes and exact gate probabilities for the LCM experiment.

The labels come from actual proper divisors. No primality test is used to
classify a summand. A separate check verifies reconstruction of every
nonempty label. For the signed variants only mixed rows have modified weight.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction
from math import gcd,isqrt,lcm,comb
import argparse
import json
import numpy as np
from rough_positive import odd_primes


def divisors(m):
    return [d for d in range(2,m) if m%d==0]


def squarefree_odd(m):
    return m>1 and m%2==1 and all(m%(r*r) for r in range(3,isqrt(m)+1,2))


def recover(n,D):
    if D<n:
        return tuple(sorted([D,n-D]))
    delta=n*n-4*gcd(n,D)*D
    v=isqrt(delta)
    assert v*v==delta
    return (n-v)//2,(n+v)//2


def labels(n):
    pairs=[]
    rows={}
    for x in range(3,n//2+1,2):
        y=n-x
        if not (squarefree_odd(x) and squarefree_odd(y)):
            continue
        sx,sy=divisors(x),divisors(y)
        D=lcm(*sx,*sy)
        if D==1:
            pairs.append((x,y))
            continue
        assert D not in rows and recover(n,D)==(x,y)
        assert squarefree_odd(D)
        rows[D]=(x,y,0 if sx and sy else (x if not sx else y))
    return rows,pairs


def qr_tables(n,rows):
    # Full list of auxiliary primes. All exceed every label.
    Y=n**3
    assert n>=10 and 2*Y<2**31
    prime=odd_primes(2*Y+2)
    ell=(np.flatnonzero(prime).astype(np.int32)*2+1)
    ell=ell[(ell>=Y)&(ell<=2*Y)]
    cache={}
    def sign(d):
        out=np.zeros(len(ell),dtype=bool)
        p=3
        while d>1:
            if d%p==0:
                if p not in cache:
                    sq=np.zeros(p,dtype=bool)
                    v=np.arange(1,p,dtype=np.int64)
                    sq[v*v%p]=True
                    non=~sq[ell%p]
                    if p%4==3:
                        non^=(ell%4==3)
                    cache[p]=non
                out^=cache[p]
                d//=p
            p+=2
        return out
    idx=[0,len(ell)//3,len(ell)//2,len(ell)-1]
    for d in rows:
        minus=sign(d)
        for j in idx:
            q=int(ell[j])
            assert (pow(d,(q-1)//2,q)==q-1)==bool(minus[j])
        yield (d,minus)


def as_rational(x):
    return dict(num=x.numerator,den=x.denominator)


def exact(n,hist,atom=False):
    # hist key is (positive weights in first group, negative weights
    # in first group, positive weights in second, negative weights in second)
    # A fair final sign swaps the groups with probability one half.
    q=Fraction(1,n)
    a=1-q
    cache={}
    def zero(i,j):
        if (i,j) not in cache:
            cache[i,j]=sum(comb(i,h)*comb(j,h)*q**(2*h)*a**(i+j-2*h)
                           for h in range(min(i,j)+1))
        return cache[i,j]
    half=both=Fraction()
    if atom:
        assert all(j==0 and l==0 for i,j,k,l in hist)
    for (i,j,k,l),v in hist.items():
        x,y=zero(i,j),zero(k,l)
        half+=(x+y)*v
        both+=x*y*v
    den=sum(hist.values())
    r=a if atom else Fraction(1)
    miss=r*half/(2*den)
    jointmiss=r*both/den
    cov=jointmiss-miss**2
    return dict(marginal=float(1-miss),joint=float(1-2*miss+jointmiss),
                scaled=float(n*cov),cov_exact=as_rational(cov),
                meets=n*cov>=Fraction(-1,100))


def run(n):
    rows,pairs=labels(n)
    assert rows
    # a deterministic signed input on mixed rows, retaining every
    # two-composite row. Also test the deletion of all mixed rows.
    bins=None
    for d,minus in qr_tables(n,rows):
        if bins is None:
            bins=np.zeros((6,len(minus)),dtype=np.int16)
        atom=rows[d][2]
        if atom==0:
            bins[0]+=~minus
            bins[1]+=minus
        elif atom%4==1:
            bins[2]+=~minus
            bins[3]+=minus
        else:
            bins[4]+=~minus
            bins[5]+=minus
    r,s,u,v,w,x=bins
    zero=np.zeros_like(r)
    def grouped(i,j,k,l):
        # exact histogram of four integer counts without tuple conversion per prime
        b=len(rows)+1
        keys=(((i.astype(np.int64)*b+j)*b+k)*b+l)
        vals,freq=np.unique(keys,return_counts=True)
        return {(a//b**3,a//b**2%b,a//b%b,a%b):z for a,z in zip(vals.tolist(),freq.tolist())}
    first=grouped(r+u+w,zero,s+v+x,zero)
    signs=grouped(r+u,w,s+v,x)
    erased=grouped(r,zero,s,zero)
    R=sum(1+(a!=b) for a,b in pairs)
    return dict(N=n,M=len(rows),ordered_R=R,records=sorted(rows.items()),Y=n**3,
                number_aux_primes=len(r),singles=sum(bool(rec[2]) for rec in rows.values()),
                actual=exact(n,first,bool(pairs)),without_pairs=exact(n,first),
                signed_mixed=exact(n,signs),no_mixed=exact(n,erased),
                histogram=sorted(first.items()),
                signed_histogram=sorted(signs.items()))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('centers',type=int,nargs='*',default=[
        30,34,40,48,50,56,60,64,70,72,80,84,90,96,100,110,120,128,144,160,180,200,240])
    args=ap.parse_args()
    print(json.dumps([run(n) for n in args.centers],separators=(',',':')))

