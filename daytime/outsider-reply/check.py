"""Finite checks for the outsider note. Python 3.10+, standard library only.
No network, file writes, zero tables, or conjectural estimates are used here.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import comb, factorial, gcd, isqrt, log, prod, sin, pi
from cmath import exp


def one_sided(r):
    a = {0: F(1), 1: -prod(F(4*j*j, 4*j*j-1) for j in range(1, r+1))}
    for j in range(1, r+1):
        a[4*j*j] = F(2*(-1)**j * factorial(r)**2,
                     (1-4*j*j)*factorial(r-j)*factorial(r+j))
    return a


def test_one_sided():
    for r in range(1, 41):
        a = one_sided(r)
        for k in range(r+1):
            assert sum(c*t**k for t, c in a.items()) == 0
        assert sum(abs(c) for c in a.values()) < 4
        assert sum(c*F(1, 4**t) for t, c in a.items()) > F(3, 5)
    print("PASS exact one-sided moments, norm and principal coefficient, r = 1..40")


def bilateral(r):
    b = F(7, 2)
    # The sinc factor is the only nonrational coefficient here.
    a = {k: (-1)**k * (sin(.01*k)/(.01*k) if k else 1.)**2
         * comb(2*r, r+k)/comb(2*r, r) for k in range(-r, r+1)}
    correction = 2 - sum(c*float(b**(-k)) for k, c in a.items())
    for j in range(r):
        a[-1-j] += correction * float(F(comb(r-1, j)*(-1)**(r-1-j), 1)
                                      / (b*(b-1)**(r-1)))
    return a


def test_bilateral():
    b = F(7, 2)
    for r in range(2, 13):
        a = bilateral(r)
        assert a[0] == 1
        assert abs(sum(c*float(b**(-t)) for t, c in a.items())-2) < 2e-8
        for k in range(11):
            d = k/10000
            assert abs(sum(c*exp(-1j*d*log(float(b))*t)
                           for t, c in a.items())) < 0.001
        # If m+n = kN at scale N*b**j, the cosine argument divided by pi is even.
        for j in range(1, r+1):
            v = F(7**r, 1)/b**j
            assert v.denominator == 1 and v.numerator % 2 == 0
        assert 7**r % 2 == 1
    print("PASS bilateral filter, r = 2..12 (floating polynomial, exact parity)")


def prime_and_mobius(n):
    primes = [False, False] + [True]*(n-1)
    mu = [0] + [1]*n
    for p in range(2, n+1):
        if primes[p]:
            for t in range(2*p, n+1, p):
                primes[t] = False
            for t in range(p, n+1, p):
                mu[t] *= -1
            for t in range(p*p, n+1, p*p):
                mu[t] = 0
    return primes, mu


def divisor_split(n, d0, primes, mu, delete_pairs=False):
    # Store integer coefficients of log(p)*log(q), with q prime dividing k.
    # Treat (p,q) as an ordered symbol, so no floating log comparison is needed.
    small, blocks = defaultdict(int), defaultdict(int)
    for p in range(2, n):
        if not primes[p] or (delete_pairs and primes[n-p]):
            continue
        m = n-p
        for d in range(1, m//2+1):
            if not mu[d] or m % d:
                continue
            k = m//d
            if d > d0:
                blocks[k, p] += mu[d]
                continue
            u, q = k, 2
            while q*q <= u:
                while u % q == 0:
                    small[p, q] += mu[d]
                    u //= q
                q += 1
            if u > 1:
                small[p, u] += mu[d]
    return small, blocks


def test_deletions():
    primes, mu = prime_and_mobius(1024)
    count = 0
    for n in range(4, 1025, 2):
        for d0 in {1, isqrt(n), max(1, isqrt(n)//2)}:
            a, tail = divisor_split(n, d0, primes, mu)
            c, new_tail = divisor_split(n, d0, primes, mu, True)
            assert tail == new_tail
            diff = {key: a[key]-c[key] for key in set(a)|set(c) if a[key] != c[key]}
            target = {(p, n-p): 1 for p in range(2, n) if primes[p] and primes[n-p]}
            assert diff == target
            count += 1
    print("PASS exact deletion and small-divisor change,", count, "(N,D) cases")


def test_character_identity():
    # All characters mod 2p, tabulated with a primitive root mod p.
    for p in (5, 7, 11, 13, 17, 19, 29, 47, 101):
        n = 2*p
        g = next(u for u in range(2, p)
                 if len({pow(u, j, p) for j in range(p-1)}) == p-1)
        idx = {pow(g, j, p): j for j in range(p-1)}
        for t in (0, 1, 2):
            # Arbitrary integer weights within the support in the note.
            w = {m: m % 13 + 1 for m in range(1, n)
                 if gcd(m, n) == 1 and n < 3*m*4**t < 2*n}
            row = sum((-1)**h * abs(sum(c * exp(2j*pi*h*idx[m % p]/(p-1))
                                         for m, c in w.items()))**2
                      for h in range(p-1))/(p-1)
            target = sum(c*w.get(n-m, 0) for m, c in w.items())
            assert abs(row-target) < 1e-7
            if t:
                assert target == 0
    print("PASS character sign and empty scales (floating), 9 moduli of the form 2p")


if __name__ == "__main__":
    test_one_sided()
    test_bilateral()
    test_deletions()
    test_character_identity()
