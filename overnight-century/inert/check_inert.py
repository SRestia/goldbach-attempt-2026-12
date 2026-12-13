"""Finite arithmetic checks for I1-I5. No asymptotic claim is tested here."""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction as F
from math import atan2, cos, gcd, isqrt, log, prod, sin
from itertools import product
from typing import Iterable


def chi4(n: int) -> int:
    return (0, 1, 0, -1)[n & 3]


def smallest_factor(limit: int) -> list[int]:
    table = list(range(limit + 1))
    for p in range(2, isqrt(limit) + 1):
        if table[p] == p:
            for n in range(p * p, limit + 1, p):
                if table[n] == n:
                    table[n] = p
    return table


def factor(n: int, sieve: list[int]) -> dict[int, int]:
    a: dict[int, int] = defaultdict(int)
    while n > 1:
        p = sieve[n]
        a[p] += 1
        n //= p
    return dict(a)


def divisors(factors: dict[int, int]) -> Iterable[int]:
    ds = [1]
    for p, e in factors.items():
        ds = [a * p**i for a in ds for i in range(e+1)]
    return ds


def check_i1(limit: int, sieve: list[int]) -> None:
    # Verify polynomial coefficients in log p, rather than floating values.
    tested = 0
    for m in range(1, limit + 1, 2):
        f = factor(m, sieve)
        ps = sorted(f)
        sf = all(e == 1 for e in f.values())
        n = len(f)
        for signs in product([-1, 1], repeat=n):
            A = 0
            twice_B = [0] * n
            for mask in range(1 << n):
                ch = 1
                for i in range(n):
                    if mask >> i & 1:
                        ch *= signs[i]
                A += (-1)**mask.bit_count() * ch
                for i in range(n):
                    twice_B[i] += ch * (-1 if (mask >> i & 1) else 1)
            assert A == (1 << n if all(z < 0 for z in signs) else 0)
            for i, p in enumerate(ps):
                assert twice_B[i] == (1 << n if signs.count(-1)==1 and signs[i]<0 else 0)
                assert int(sf)*A*twice_B[i] == 4*int(m == p and signs[i]<0)
            tested += 1
    print("I1 exact sign/prime-power tests", tested)


def check_i2_i3(limit: int, sieve: list[int]) -> None:
    # Euler constant term and logarithmic derivative (divided by log r).
    ntests = 0
    for r in range(3, limit, 2):
        if sieve[r] != r:
            continue
        chi = chi4(r)
        cs = F(1) - F(1, r*(r-1)) + F(chi, r)
        cp = -F(chi, r)
        u = F(2*(r-1), r-2) if chi == 1 else 0
        w = 1 + u/r if u else F(1)
        w_der = -u/r if u else F(0)
        sr = F(r*(r-2), (r-1)**2)
        assert sr * (1-F(1,r)) * w == cs
        assert 2*cp/cs - (F(1,r-1) + w_der/w) == (
            (F(2,r)/cs if chi < 0 else 0) - F(1,r-1))
        if chi == 1:
            g = F(2*(r-1), r*r-2)
            assert u/(r+u) == g == F(2,r)/cs
            assert -1-2*cp/cs == -(1-g)
        ntests += 1
    print("I2-I3 exact split/inert Euler factors", ntests)


def check_counts(N: int, sieve: list[int]) -> None:
    regs: dict[int, float] = defaultdict(float)
    by_s: dict[int, float] = defaultdict(float)
    shifted = goldbach = Bsum = 0.0
    for p in range(3, N, 2):
        if sieve[p] != p:
            continue
        m = N-p
        f = factor(m,sieve)
        if any(e >= 2 for e in f.values()):
            continue
        if m % 4 != 3:
            continue
        Bsum += log(p) * sum(chi4(d)*log(m/(d*d)) for d in divisors(f) if d*d<m)
        inert = [r for r in f if chi4(r)<0]
        if len(inert) == 1:
            q = inert[0]
            s = m//q
            weight = log(p)*log(q)
            shifted += weight * (1 << (len(f)-1))
            if s == 1:
                goldbach += weight
            if p != q:
                by_s[s] += weight
            elif s > 0:
                regs[s] += weight
    assert abs(Bsum-shifted) < 1e-7*max(1,abs(Bsum))
    rcount = defaultdict(int)
    feat = defaultdict(float)
    K = int(log(N)**1.5)
    modes = [0.0]*K
    for x in range(0, isqrt(N)+1):
        for y in range(1, isqrt(N-x*x)+1):
            s = x*x+y*y
            if s not in by_s:
                continue
            theta = atan2(y,x)
            rcount[s] += 1
            feat[s] += min(1., (sin(2*K*theta)/(K*sin(2*theta)))**2) if x and y else 1.
            for k in range(K):
                modes[k] += by_s[s]*cos(4*k*theta)
    for s in by_s:
        assert rcount[s] == 2**len(factor(s,sieve))
    total = sum(feat[s]*b for s,b in by_s.items())
    trigon = modes[0]/K + sum(2/K * (1-k/K)*modes[k] for k in range(1,K))
    assert abs(total-trigon) < 1e-8*max(1,total)
    assert abs(modes[0]+sum(b*2**len(factor(s,sieve)) for s,b in regs.items()) - shifted) < 1e-7*max(1,shifted)
    print(f"N {N:>8}  B {shifted/N:.6f}  prime q=3 mod4 {goldbach/N:.6f}  K {K:>4}  angular {total/N:.6f}  k=0 part {modes[0]/(K*N):.6f}")


def legendre(a: int, p: int) -> int:
    v = pow(a, (p-1)//2, p)
    return -1 if v == p-1 else v


def check_i5(limit: int, sieve: list[int]) -> None:
    masks = 0
    signs = 0
    for s in range(1, limit+1, 4):
        sf = factor(s, sieve)
        if any(chi4(r) != 1 or e != 1 for r,e in sf.items()):
            continue
        for q in (3, 7, 11, 19, 43, 163):
            for a in divisors(sf):
                eta = prod(legendre(q*(s//r),r) for r in sf if a%r == 0)
                assert eta == prod(legendre(q*(s//a),r) for r in sf if a%r == 0)
                if a == s:
                    assert eta == legendre(s,q)
                masks += 1
        if s > 10000:
            continue
        classes = defaultdict(int)
        for v in range(s):
            if gcd(v,s) != 1:
                continue
            classes[tuple(legendre(v*(s//r),r) for r in sf)] += 1
        assert len(classes) == 2**len(sf)
        assert len(set(classes.values())) == 1
        signs += len(classes)
    print("I5 exact reciprocity and uniform class-vector tests", masks, signs)


if __name__ == "__main__":
    ns = [120, 210, 10000, 65536, 100002, 300300, 500006, 1000000]
    spf = smallest_factor(max(ns))
    check_i1(8192, spf)
    check_i2_i3(100000, spf)
    check_i5(50000, spf)
    print("Counts normalized by N; p=q dividing N included in B and prime, excluded from angles")
    for N in ns:
        check_counts(N, spf)
