"""Exhaustive finite checks for 41, using exact rational arithmetic."""
from fractions import Fraction
from itertools import product
from math import gcd, prod


def primes(n):
    return [p for p in range(2, n+1)
            if n % p == 0 and all(p % q for q in range(2, p))]


def phi(n):
    return sum(gcd(a, n) == 1 for a in range(1, n+1))


def rho(n, d):
    return prod(Fraction(p if n % p == 0 else p-1, p+1)
                for p in primes(n*d))


def finite_mean(n, d):
    # Fix the primitive direction e_1. The whole group is conjugation-invariant.
    m = n*d
    m1 = m*prod(p for p in primes(d) if n % p)
    good = total = 0
    for a,b,c,f in product(range(m1),repeat=4):
        det = a*f-b*c
        if gcd(det, m1) != 1:
            continue
        total += 1
        good += ((det-1) % m == (a+f-2) % m == (a-1) % d ==
                 c % d == 0 and gcd(c//d, m) == 1)
    lhs = Fraction(good, total)/rho(n, d)
    rhs = Fraction(phi(n), m*phi(m)**2)
    assert lhs == rhs, (n,d,lhs,rhs)
    print(f'N={n}, D={d}, M1={m1}, hits={good}/{total}, normalized={lhs}')


def lift(n, d, sign):
    # Enumerate rank-one F with trace +/- ND and first coordinate tests.
    m, w = n*d, sign*d
    rad = prod(primes(m))
    vectors = [(x,y) for x,y in product(range(rad), repeat=2) if gcd(x,y,rad)==1]
    count = actual = 0
    for a in range(-m, m+1):
        f = sign*m-a
        for c in range(-m, m+1):
            if c and a*f % c:
                continue
            if not c and a*f:
                continue
            for b in (range(-m,m+1) if not c else (a*f//c,)):
                count += 1
                ok = gcd(a,b,c,f) == d
                actual += ok
                # When F is divisible by D, dependence is only modulo rad(M).
                # Otherwise test every lift modulo D rad(M).
                if ok:
                    hits = sum(gcd((x*(c*x+f*y)-y*(a*x+b*y))//d,m)==1
                               for x,y in vectors)
                    assert Fraction(hits,len(vectors)) == rho(n,d)
                else:
                    for x,y in product(range(d*rad),repeat=2):
                        if gcd(x,y,m)>1:
                            continue
                        u,v = a*x+b*y,c*x+f*y
                        assert (u % d or v % d or gcd((x*v-y*u)//d,m)>1)
    print(f'N={n}, D={d}, sign={sign}, integral primitive={actual}/{count}')


if __name__ == '__main__':
    for n,d in ((2,1),(2,2),(2,3),(2,4),(3,2),(3,3),(4,2),
                (4,3),(5,2),(6,2),(6,3),(6,4),(6,6),(9,3)):
        finite_mean(n,d)
    for n,d in ((2,2),(2,3),(3,2),(4,2),(6,3),(6,6)):
        for sign in (-1,1):
            lift(n,d,sign)
