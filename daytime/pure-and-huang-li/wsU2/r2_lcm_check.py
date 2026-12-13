"""Integer interval checks for the LCM effective-support criterion.

Run D:/anaconda/python.exe -B -I r2_lcm_check.py
The proper-divisor computation uses no primality oracle. Prime-power
classification is checked separately using an ordinary sieve.
"""
from collections import Counter
from decimal import Decimal, localcontext
from math import isqrt, lcm
from fractions import Fraction
from array import array


def log_bounds(n):
    # Log n by range reduction to [1,2] followed by the artanh series.
    r = n.bit_length()-1
    z = Fraction(n-2**r, n+2**r)
    def approx(t):
        return sum(2*t**j/j for j in range(1, 50, 2))
    c = r*approx(Fraction(1, 3))+approx(z)
    return c, c + Fraction(3*(r+1), 3**51)


def make_tables(n):
    div_lcm = array('I', [1])*(n+1)
    for d in range(3, n//3+1, 2):
        for m in range(3*d, n+1, 2*d):
            div_lcm[m] = lcm(div_lcm[m], d)
    primes = bytearray([1])*(n+1)
    primes[0:2] = bytes(2)
    for p in range(2, isqrt(n)+1):
        if primes[p]:
            primes[p*p::p] = bytes((n-p*p)//p+1)
    power = bytearray(n+1)
    thinned = bytearray(n+1)
    rank = 0
    for p in range(3, n+1, 2):
        if not primes[p]:
            continue
        rank += 1
        r = rank.bit_length()-1
        omit = r >= 6 and rank % ((r+4)//5) == 0
        x, e = p, 1
        while x <= n:
            assert x//div_lcm[x] == p
            power[x] = e
            thinned[x] = omit
            x, e = x*p, e+1
    for m in range(3, n+1, 2):
        assert bool(power[m]) == (m != div_lcm[m])
    return power, thinned


SCALE = 10**18


def weight(n, e):
    if not e:
        return SCALE, SCALE
    degree = 2*e**2
    with localcontext() as ctx:
        ctx.prec = 55
        w = int(SCALE*Decimal(n)**(Decimal(1)/degree))
    target = n*SCALE**degree
    while w**degree > target:
        w -= 1
    while (w+1)**degree <= target:
        w += 1
    assert w**degree <= target < (w+1)**degree
    return w, w+1


def calc(n, power, thinned, omit, title):
    def exponent(m):
        if (omit and m in omit) or (thinned and thinned[m]):
            return 0
        return power[m]
    counts = Counter((exponent(a), exponent(n-a)) for a in range(3,n-2,2))
    assert sum(counts.values()) == n//2-2
    wt = [weight(n,e) for e in range(max(power[:n])+1)]
    s0, s1, q0, q1 = 0, 0, 0, 0
    for (a,b), count in counts.items():
        x, y = wt[a][0]*wt[b][0], wt[a][1]*wt[b][1]
        s0 += x*count
        s1 += y*count
        q0 += x*x*count
        q1 += y*y*count
    lo, hi = log_bounds(n)
    lower, upper = lo*Fraction(s0*s0, 2*n*q1), hi*Fraction(s1*s1, 2*n*q0)
    assert upper-lower < Fraction(1,10**13)
    assert (upper <= 1) or (lower > 1)
    matched = counts[1,1]
    m = sum(num for (i,j),num in counts.items() if i == 1)
    assert (not matched) or upper < 1
    print(f"{n:8} {title:12} M={m:7} R={matched:7} "
          f"K*log(N)/(2N)={float(lower):.10f} "
          f"{'pass' if upper <= 1 else 'fail'}")


if __name__ == '__main__':
    values = (10000, 100000, 200000, 1000000, 1000004, 1048576, 2000000)
    power, thin = make_tables(max(values))
    for n in values:
        removed = {p for p in range(n//2, n-2) if power[p]==power[n-p]==1}
        calc(n, power, None, None, "original")
        calc(n, power, None, removed, "high-deleted")
        calc(n, power, thin, removed, "rank+deleted")
