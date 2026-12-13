"""Exact parity counts and integer logarithmic divisor identities for round 2.

Python -B ji_gb_r2_checks.py
All products in the tests are accumulated as integers. The displayed ratios
are rounded. The integer weight of a prime is floor(64*log2(p)), evaluated
using bit_length, without rounding logarithms on the machine.
"""
import math
from fractions import Fraction
import numpy as np

CASES = [10000, 30030, 65536, 100000, 262144, 510510, 1000000,
         1048576, 1201200, 2000000]
LIMIT = max(CASES)


def tables(N):
    prime = np.ones(N+1, dtype=bool)
    prime[:2] = False
    for q in range(2, math.isqrt(N)+1):
        if prime[q]:
            prime[q*q::q] = False
    sign = np.ones(N+1, dtype=np.int8)
    mu = np.ones(N+1, dtype=np.int8)
    omega = np.zeros(N+1, dtype=np.int8)
    logs = np.zeros(N+1, dtype=np.int32)
    powers = np.zeros(N+1, dtype=np.int32)
    for q in map(int, np.flatnonzero(prime)):
        lq = (q**64).bit_length()-1
        omega[q::q] += 1
        logs[q::q] += lq
        mu[q::q] *= -1
        if q*q <= N:
            mu[q*q::q*q] = 0
        v = q
        while v <= N:
            powers[v] = lq
            sign[v::v] *= -1
            v *= q
    assert np.array_equal(powers > 0, omega == 1)
    sign[0] = mu[0] = 0
    return prime, sign, mu, omega, logs, powers


def scores(N, mu, logs, powers):
    low, high, center = (np.zeros(N+1, dtype=np.int64) for _ in range(3))
    # If 4L(d)<3L(rad n), then d < 2**(3*L(N)/4+omega(d)/64).
    # For N <= 2*10**6, omega(d) <= 7; taking 2*N**.75 is safe.
    assert N <= 2000000
    for d in range(1, int(2*N**.75)+2):
        s = int(mu[d])
        if not s:
            continue
        sl = slice(d, None, d)
        x = logs[sl]
        y = logs[d]
        low[sl] += s*np.maximum(x-4*y, 0)
        high[sl] += s*np.maximum(3*x-4*y, 0)
        center[sl] += s*np.maximum(x-2*y, 0)
    assert max(int(abs(a).max()) for a in (low, high, center)) < 10**7
    assert np.array_equal(high*high-low*low, 8*powers.astype(np.int64)**2)
    return center


def check_case(n, prime, sign, omega, powers, center):
    a = slice(1, n)
    sig = sign[a]
    opposite = sig[::-1]
    counts = [np.count_nonzero((sig == s) & (opposite == t))
              for s, t in [(-1,-1),(-1,1),(1,-1),(1,1)]]
    assert sum(counts) == n-1 and counts[1] == counts[2]
    isprime = prime[a]
    pairs = np.count_nonzero(isprime & isprime[::-1])
    odd = (sig == -1) & (opposite == -1)
    coprime = np.gcd(np.arange(1, n), n) == 1
    rough = np.ones(n, dtype=bool)
    for p in np.flatnonzero(prime[:int(n**.2)+1]):
        rough[::p] = False
    z = rough[1:] & rough[:0:-1]
    print("parity", n, *counts, np.count_nonzero(odd & coprime),
          np.count_nonzero(odd & z), pairs)
    u = center[a]
    v = powers[a].astype(np.int64)
    c = u-v
    om = omega[a]
    assert not np.any(c[om % 2 == 1])
    # The upper bound is checked before each dot product.
    def dot(x, y):
        assert int(abs(x).max())*int(abs(y).max())*len(x) < 2**63
        return int(x @ y[::-1])
    f, g, h, r = dot(u,u), dot(v,u), dot(c,c), dot(v,v)
    assert 2*g-f+h == r
    s2 = np.where(om == 2, c, 0)
    tail = c-s2
    h22, h24, h44 = dot(s2,s2), dot(s2,tail), dot(tail,tail)
    assert h22+2*h24+h44 == h
    rp = np.where(isprime, v, 0)
    rprime = dot(rp,rp)
    print("signed", n, f, g, h, r, h22, h24, h44, rprime)
    if r:
        print("ratios",n,*(round(x/r, 6) for x in (f, g, h, h22, 2*h24, h44, rprime)))
    if n in (65536, 1048576, 1201200, 2000000):
        for k in [4, 5, 6, 8, 10, 12, 16, 20, 24]:
            # Integer comparisons are used even at exact threshold powers.
            bound = 1
            while (bound+1)**k <= n:
                bound += 1
            keep = np.ones(n, dtype=bool)
            for p in np.flatnonzero(prime[:bound+1]):
                keep[p::p] = False
            good = keep[1:] & keep[:0:-1]
            sqfree = np.ones(n, dtype=bool)
            for p in np.flatnonzero(prime[:math.isqrt(n)+1]):
                sqfree[p*p::p*p] = False
            pure = good & sqfree[1:] & sqfree[:0:-1]
            print("rough", n, k, bound, dot(c*good,c), dot(c*pure,c),
                  dot(abs(u)*~good,abs(u)), dot(abs(u), abs(u)))
    if n == 1048576:
        verify_shadow(sig, v, u, c)


def verify_shadow(sig, v, u, c):
    """Pair weights. This construction is only meant to test the moments below."""
    rev = lambda x: x[::-1]
    pp = (v>0) & (rev(v)>0)
    cross = ((v>0) & (rev(c)>0)) | ((c>0) & (rev(v)>0))
    cc = (c!=0) & (rev(c)!=0)
    assert not np.any(pp & cross | pp & cc | cross & cc)
    R = int(v @ rev(v))
    Pplus = int(v @ rev(np.maximum(c,0)))
    H = int(c @ rev(c))
    assert Pplus >= R and H >= R > 0
    delta = [(pp, Fraction(-1)), (cross, Fraction(R,Pplus)), (cc, -Fraction(R,H))]
    classes = []
    for s, t in [(-1,-1),(-1,1),(1,-1),(1,1)]:
        group = (sig == s) & (rev(sig) == t)
        classes.append(group)
        free = group & ((u==0) | (rev(u)==0))
        assert np.any(free)
        shift = -sum(d*int(np.count_nonzero(mask & group)) for mask,d in delta)
        delta.append((free, shift/int(np.count_nonzero(free))))
    seen = np.zeros(len(v), dtype=bool)
    for mask,d in delta:
        assert not np.any(seen & mask) and -1 <= d <= 1
        seen |= mask
    def change(quantity):
        return sum(d*int(quantity[mask].sum(dtype=np.int64)) for mask,d in delta)
    for test in classes + [u*rev(u), v*rev(u), u*rev(v)]:
        assert change(test) == 0
    assert change(v*rev(v)) == -R
    assert change(c*rev(c)) == -R
    assert delta[4][1] == delta[5][1]
    print("shadow R Pplus H Hnew",R,Pplus,H,H-R)
    print("shadow masses and weights", [(int(mask.sum()),str(1+d)) for mask,d in delta])


def test_parameters(mu, logs, powers, center):
    ns = (65536, 262144, 1048576, 1201200, 2000000)
    print("profile s N [C2,Cs]/R [C2,Cs-C2]/R [C2,Us]/R")
    for num, den in [(3,1),(5,2),(9,4),(17,8),(33,16),(65,32),(2,1)]:
        us = np.zeros(len(mu), dtype=np.int64)
        for d in range(1, 2*math.isqrt(LIMIT)+2):
            if not mu[d]:
                continue
            us[d::d] += int(mu[d])*np.maximum(den*logs[d::d]-num*logs[d],0)
        if num == 2:
            assert np.array_equal(us,center)
        assert np.array_equal(us[powers>0], den*powers[powers>0])
        for n in ns:
            u,v,s = center[1:n],powers[1:n].astype(np.int64),us[1:n]
            c,cs = u-v, s-den*v
            assert max(int(np.abs(z).max()) for z in [u,v,s,c,cs])**2*n*den < 2**63
            R = int(v @ v[::-1])
            H = int(c @ c[::-1])
            mixed = int(c @ cs[::-1])
            total = int(c @ s[::-1])
            assert mixed == total-den*int(c @ v[::-1])
            print("profile",str(Fraction(num,den)),n,
                  *(round(x/(den*R),6) for x in (mixed,mixed-den*H,total)))


def run():
    prime, sign, mu, omega, logs, powers = tables(LIMIT)
    center = scores(LIMIT, mu, logs, powers)
    print("parity N -- -+ +- ++ --coprime --rough PP")
    print("signed N UU LambdaU CC LambdaLambda C2C2 C2C4plus C4plusC4plus primesOnly")
    print("ratios N UU LambdaU CC C2C2 2*C2C4plus C4plusC4plus primesOnly over LambdaLambda")
    for n in CASES:
        check_case(n, prime, sign, omega, powers, center)
    test_parameters(mu, logs, powers, center)
    print("All integer checks passed through", LIMIT)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required.")
    run()
