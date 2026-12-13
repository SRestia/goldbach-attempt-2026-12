"""Exact finite diagnostics for the Hecke product and the moving residue phase."""

from collections import Counter
from fractions import Fraction
from math import gcd, lcm
from random import Random


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def hecke_product(x, y):
    z = Counter()
    for a, ca in x.items():
        for b, cb in y.items():
            for d in divisors(gcd(a, b)):
                z[a * b // (d * d)] += ca * cb
    return z


def check_hecke():
    trials = 0
    for a in range(1, 14):
        for b in range(1, 14):
            for c in range(1, 14):
                x, y, z = ({i: 1} for i in (a, b, c))
                lhs = hecke_product(hecke_product(x, y), z)
                rhs = hecke_product(x, hecke_product(y, z))
                assert lhs == rhs
                expected = Counter()
                for d in divisors(gcd(a, b)):
                    for e in divisors(gcd(a * b // (d * d), c)):
                        expected[a * b * c // (d * e) ** 2] += 1
                assert lhs == expected
                trials += 1
    print("Hecke triple-product checks", trials)


def check_exponents():
    th = Fraction(7, 64)
    trials = [0, 0]
    for a in range(460, 560):
        for e in range(1, 240):
            alpha = Fraction(a, 1000)
            eta = Fraction(e, 1000)
            delta = 2 * alpha - 1
            lam = delta + eta
            if delta < 0:
                if not (alpha > Fraction(15, 32)
                        and Fraction(1, 6) <= eta < 2 * (1-alpha-th/3)/5):
                    continue
                omega = eta
                assert 2 * (1-alpha-th/3)/5 > Fraction(2, 3)-alpha
                trials[0] += 1
            else:
                if eta <= delta:
                    continue
                omega = eta - delta - Fraction(1, 100000)
                if not (5*eta/2+11*delta/6 < Fraction(1, 2)-th/3
                        and 3*(eta+delta)/2 < Fraction(1, 3)-th/3):
                    continue
                trials[1] += 1
            q, b = 4*eta-omega, 2*eta-omega
            assert lam >= 0 and lam+omega < 2*eta and alpha+eta < 1
            assert 2*lam < alpha and 0 <= omega <= eta
            loss = (lam-alpha + max(delta, 0)/2 + th/3
                    + max(q, Fraction(1, 2))/3 + max(q, 3*b)/6)
            assert loss < 0
    print("Strict V18, V19 parameter checks", trials)


def inverse(n, q):
    return pow(n, -1, q)


def revised(N, h, v, s, ell, d0, D0, w, u):
    a = gcd(s, ell)
    ss = s // a
    assert gcd(ell, ss) == 1
    z = u + d0 * w * inverse(ell, ss)
    q = w * ss
    if gcd(w, v * a) * gcd(z, q) != 1:
        return None
    return Fraction(-N * h * inverse(D0*a*v*z, q), q) % 1


def original(N, h, v, s, ell, d0, D0, w, u):
    r = d0*w + ell*u
    if gcd(w, v) * gcd(r, w*s) != 1:
        return None
    return Fraction(-N*h*ell*inverse(D0*r*v, w*s), w*s) % 1


def check_phases():
    rng = Random(151230)
    originals = combined = extended = noncoprime = 0
    for _ in range(160000):
        N = 2 * rng.randrange(1, 500)
        v, vp, s, sp, w = [rng.randrange(1, 52) for _ in range(5)]
        A, B = lcm(v, vp), lcm(s, sp)
        D0 = rng.randrange(1, 14)
        if gcd(A, B) * gcd(A*B, D0) * gcd(D0, w) != 1:
            continue
        d0 = rng.choice(divisors(D0))
        ell = rng.choice((-1, 1)) * rng.randrange(1, 50)
        a = gcd(B, ell)
        B0 = B // a
        if gcd(ell, d0) * gcd(ell*a, B0) != 1:
            continue
        u, h, hp = [rng.randrange(-100, 100) for _ in range(3)]
        x = revised(N, h, v, s, ell, d0, D0, w, u)
        y = revised(N, hp, vp, sp, ell, d0, D0, w, u)
        if gcd(ell, w) == 1:
            assert x == original(N, h, v, s, ell, d0, D0, w, u)
            assert y == original(N, hp, vp, sp, ell, d0, D0, w, u)
            originals += 2
        p = D0*A*a
        D = w * B0
        z = u + d0*w*inverse(ell, B0)
        legal = gcd(w, p)*gcd(z, D) == 1
        assert legal == (x is not None and y is not None)
        if legal:
            R = hp * (A*B//(vp*sp)) - h * (A*B//(v*s))
            assert (x-y) % 1 == Fraction(N*R*inverse(p*z, D), D) % 1
            combined += 1
            extended += gcd(ell, w) > 1
            noncoprime += gcd(w, B0) > 1
    print("signed 30 original, joint, extra, shared-modulus checks",
          originals, combined, extended, noncoprime)
    assert min(originals, combined, extended, noncoprime) > 0


if __name__ == "__main__":
    check_hecke()
    check_exponents()
    check_phases()
