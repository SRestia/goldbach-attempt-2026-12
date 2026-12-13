"""Finite algebra and exact rational parameter checks for 13A through 13D."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from cmath import exp
from math import gcd, pi, sqrt


def divisors(n):
    return [d for d in range(1, n+1) if n % d == 0]


@lru_cache(None)
def ks(a, b, q):
    return sum(exp(2j*pi*((a*pow(x, -1, q)+b*x) % q)/q)
               for x in range(q) if gcd(x, q) == 1)


def k(a, q):
    return ks(a % q, 1, q)/sqrt(q)


def check_shear():
    n = 0
    for d, q, e, r in product(range(1, 15), repeat=4):
        N = d*q+e*r
        if gcd(d*q*e*r, N) != 1:
            continue
        for shift in range(1, 10):
            for a in divisors(e+q*shift):
                v = (e+q*shift)//a
                assert (N-d*q) % r == (N-a*v*r) % q == 0
                assert d*q+a*v*r-N == q*r*shift
                assert d*v*a-e*(d-shift*r) == shift*N
                n += 1
    print("Q1 shear identities", n)


def check_crt():
    n = sel = 0
    worst = 0.
    for u, v in product(range(1, 14), repeat=2):
        if gcd(u, v) != 1:
            continue
        for m in range(2*u*v+1):
            worst = max(worst, abs(k(m, u*v)-k(m*pow(v, -2, u), u)
                                   * k(m*pow(u, -2, v), v)))
            n += 1
    for e, a, b in product(range(1, 55), range(-10, 11), range(-8, 9)):
        lhs = ks(a, b, e)/sqrt(e)
        rhs = sum(sqrt(w)*k(a*b//(w*w), e//w)
                  for w in divisors(gcd(a, b, e)))
        worst = max(worst, abs(lhs-rhs))
        sel += 1
    assert worst < 2e-12
    print(f"Q8 and Q12 CRT {n}, Selberg {sel}, max error {worst:.3g}")


def check_affine():
    n = 0
    for p in [2, 3, 5, 7, 11, 13, 17, 19, 23]:
        for a, b, shift in product(range(1, p), repeat=3):
            if a == b:
                continue
            assert len({(a, 0), (b, 0), (a, a*shift % p),
                        (b, b*shift % p)}) == 4
            n += 1
    print("Q9 normal tuples", n)


def check_ranges():
    # Every open inequality is affine. Check the vertices or the
    # lower-dimensional equality boundary with non-strict comparisons.
    vertices = [(F(1, 2), F(1, 2)), (F(3, 5), F(1, 2)),
                (F(17, 29), F(33, 58)), (F(4, 7), F(4, 7))]
    for a, b in vertices:
        assert a+6*b <= 4 and 5*a+b <= F(7, 2)
        lam = a+b-1
        a0, b0 = b-a+2*lam, F(1, 2)-lam
        l0, u0 = a-b0, F(1, 4)-(a-b)/2
        assert 2*a0 <= a < 2*b0 and 2*lam < b0 and l0 <= u0
        assert b/2+lam < F(46, 100)
    print("Q3 vertices", len(vertices))
    ep = F(1, 10**6)
    worst = F(1)
    for tt, xx, ee, uu in product([-1, 1], repeat=4):
        tau, omega = F(1, 7)+tt*8*ep, F(3, 7)+xx*6*ep
        beta, nu = F(4, 7)+ee*2*ep, F(1, 7)+uu*20*ep
        mu = tau+2*beta-1
        margin = min(tau/2, (mu-nu)/4, (2*mu-beta+nu)/8,
                     (beta-nu)/8)-(mu-beta/2)
        worst = min(worst, margin)
        assert margin > F(1, 57)
    print("Q10 vertices 16, minimum margin", worst)


def partitions(n, top=None):
    if n == 0:
        yield ()
        return
    if top is None:
        top = n
    for j in range(min(n, top), 0, -1):
        for rest in partitions(n-j, j):
            yield (j,)+rest


def check_shapes():
    # At the limiting exponents, permit only subset sums in
    # [0,1] or {2} or [3,4] in units of 1/7.
    checked = passing = 0
    for scale in range(1, 10):
        for parts in partitions(4*scale):
            checked += 1
            sums = {0}
            for t in parts:
                sums |= {x+t for x in sums}
            if any(scale < x < 3*scale and x != 2*scale for x in sums):
                continue
            passing += 1
            assert parts[0] >= 3*scale or tuple(F(x, scale) for x in parts) in [
                (2, 2), (2, 1, 1), (1, 1, 1, 1)]
    print("Q14 limiting partitions", checked, "passing", passing)


if __name__ == "__main__":
    check_shear()
    check_crt()
    check_affine()
    check_ranges()
    check_shapes()
