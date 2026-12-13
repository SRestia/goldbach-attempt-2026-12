"""Exact enumeration of the quartic residual at selected large centres.

All accepted primality claims use trial division or a full n-1 certificate.
Negative screening uses Fermat or a nontrivial square root of unity.
No probable primes are counted on that basis alone.
"""
import csv
from functools import lru_cache
from math import gcd, isqrt
from pathlib import Path
from jlgb_shape import params


def small(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))


def composite_witness(n,a):
    if gcd(a,n)!=1:
        return a%n!=0
    d=n-1
    while d%2==0:
        d//=2
    v=pow(a,d,n)
    if v==1:
        return False
    while d<n-1:
        if v==n-1:
            return False
        v=v*v%n
        d*=2
    # If v=1, the last step into 1 used a root other than +1 or -1.
    return True


def split(n):
    for d in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%d==0:
            return d
    # Use integer gcds to split a known composite.
    for c in range(1,50):
        y=2
        span=1
        g=1
        while g==1 and span<=2**19:
            x=y
            for _ in range(span):
                y=(y*y+c)%n
            for j in range(0,span,64):
                z=y
                prod=1
                for _ in range(min(64,span-j)):
                    y=(y*y+c)%n
                    prod=(prod*(y-x))%n
                g=gcd(prod,n)
                if g>1:
                    break
            span*=2
        if g==n:
            g=1
            for _ in range(64):
                z=(z*z+c)%n
                g=gcd(z-x,n)
                if g>1:
                    break
        if 1<g<n:
            assert n%g==0
            return g
    raise ArithmeticError(('failed to split',n))


@lru_cache(None)
def factors(n):
    if n==1:
        return ()
    if prime(n):
        return (n,)
    d=split(n)
    return factors(d)+factors(n//d)


@lru_cache(None)
def prime(n):
    if n<=1000000:
        return small(n)
    if n%2==0 or any(composite_witness(n,a) for a in (2,3,5,7)):
        return False
    # If a prime ell divides n, every prime power in n-1 must then
    # divide ell-1, by the orders of the certified witnesses modulo ell.
    fac=factors(n-1)
    residual=n-1
    for q in fac:
        assert prime(q) and residual%q==0
        residual//=q
    assert residual==1
    for q in set(fac):
        for a in range(2,5000):
            if pow(a,n-1,n)!=1:
                return False
            g=gcd(pow(a,(n-1)//q,n)-1,n)
            if g==1:
                break
            if 1<g<n:
                return False
        else:
            raise ArithmeticError(('missing order certificate',n,q))
    return True


def enumerate_four(n,r):
    assert n%2==0 and gcd(n,r)==1 and len(factors(r))==2
    j,z=params(n)
    assert max(factors(r))<=z
    top=(n-2)//(r*(z+1)**3)
    q=[a for a in range(z+1,top+1) if prime(a)]
    total=distinct_total=success=distinct=0
    example=None
    for i,a in enumerate(q):
        if r*a**4>n-2:
            break
        for b0,b in enumerate(q[i:],i):
            if r*a*b**3>n-2:
                break
            for c0,c in enumerate(q[b0:],b0):
                if r*a*b*c**2>n-2:
                    break
                for d in q[c0:]:
                    p=n-r*a*b*c*d
                    if p<2:
                        break
                    total+=1
                    distinct_total+=int(a<b<c<d)
                    if n%p==0 or not prime(p):
                        continue
                    success+=1
                    distinct+=int(a<b<c<d)
                    if example is None or (example[0]==0 and a<b<c<d):
                        example=(int(a<b<c<d),p,a,b,c,d)
    if example is None:
        example=('',)*6
    return [n,r,j,z,top,len(q),total,distinct_total,success,distinct,success-distinct,*example]


if __name__=='__main__':
    cases={9:[60307179149858,76135802420998,95761128481058,120010986832580],
           15:[83032427958001552,95626260981994802,109978620339262402,126314316503126642],
           21:[9910950974422046720,10967500156865081344,12128057578643834882,13402025291133442048]}
    # An independent division check tests the recursive primality routine.
    for n in range(1000001,1000700):
        assert prime(n)==small(n)
    rows=[]
    for r,ns in cases.items():
        for n in ns:
            row=enumerate_four(n,r)
            print(row,flush=True)
            rows.append(row)
    with Path(__file__).with_name('jlgb_quartic.csv').open('w',encoding='utf-8',newline='') as f:
        wr=csv.writer(f)
        wr.writerow(['N','r','J','floor_z','top','available_large_primes',
                     'trials','distinct_trials','T_r','distinct_hits','repeated_hits',
                     'example_distinct','p','q1','q2','q3','q4'])
        wr.writerows(rows)
