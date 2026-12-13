"""Exact cyclotomic checks for the two successive Selberg transforms in 15A."""
from functools import lru_cache
from math import gcd
from random import Random


@lru_cache(None)
def factors(n):
    return tuple(d for d in range(1, n+1) if n % d == 0)


def mobius(n):
    if n == 1:
        return 1
    p = factors(n)[1]
    return 0 if n % (p*p) == 0 else -mobius(n//p)


def divide(a, b):
    assert b[-1] == 1
    a = list(a)
    q = [0]*(len(a)-len(b)+1)
    for i in range(len(q)-1, -1, -1):
        c = a[i+len(b)-1]
        q[i] = c
        if c:
            for k, v in enumerate(b):
                a[i+k] -= c*v
    return tuple(q), tuple(a[:len(b)-1])


@lru_cache(None)
def cyclotomic(d):
    a = (-1, *((0,)*(d-1)), 1)
    for b in factors(d)[:-1]:
        a, rem = divide(a, cyclotomic(b))
        assert not any(rem)
    return a


@lru_cache(None)
def units(d):
    return tuple((x, pow(x, -1, d)) for x in range(d) if gcd(x, d) == 1)


def add_kl(poly, D, scale, m, n, coeff):
    q = D//scale
    for x, y in units(q):
        poly[scale*((m*y+n*x) % q)] += coeff


def verify(p, r, m, n, j, D, sign, stats):
    assert gcd(p, D) == gcd(m, p*r) == 1 and D % r == 0
    Q = p*r
    poly = [0]*D
    inv = pow(p, -1, D)
    add_kl(poly, D, 1, m*n*inv, sign*j, -1)
    for a in factors(gcd(m,n,D)):
        for v in factors(gcd(n//a, j, D//a)):
            w = 1
            j1 = j//v
            while (d := gcd(j1, Q)) > 1:
                w *= d
                j1 //= d
            M1, n1, D1 = m//a, n//(a*v)*w, D//(a*v)
            for b in factors(gcd(n1, j1, D1)):
                for u in factors(gcd(j1//b, M1, D1//b)):
                    scale = a*v*b*u
                    D2 = D // scale
                    l, j2, n2 = m//(a*u), j//(v*w*b*u), n*w//(a*v*b)
                    assert n % (a*v*b) == 0
                    assert gcd(l*j2, Q) == 1
                    assert D2 % (r//gcd(r,v)) == 0
                    assert m*n*j == l*j2*n2*scale*scale
                    add_kl(poly,D,scale,l*j2*inv,sign*n2,mobius(a)*mobius(b)*scale)
                    stats[0] += w > 1
                    stats[1] += gcd(r,v) > 1
                    stats[2] += a*v > 1 and b*u > 1
    _, rem = divide(poly, cyclotomic(D))
    assert not any(rem), (p,r,m,n,j,D,sign,rem)


if __name__ == '__main__':
    rng = Random(19)
    stats = [0, 0, 0]
    total = 0
    for _ in range(160000):
        D = rng.randrange(1, 91)
        r = rng.choice(factors(D))
        p = rng.randrange(1, 13)
        m = rng.randrange(1, 30)
        if gcd(p,D) != 1 or gcd(m,p*r) != 1:
            continue
        n = rng.randrange(1, 99)
        j = rng.randrange(1, 99)
        sign = rng.choice([-1,1])
        verify(p, r, m, n, j, D, sign, stats)
        total += 1
    print("V6-V7 exact cyclotomic identities:", total)
    print("terms with w>1, level changed, both divisors nontrivial:", stats)
