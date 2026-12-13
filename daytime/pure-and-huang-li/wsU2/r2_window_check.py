"""Window test. Integer bounds for T, two adversarial prime subsets.

Run with D:/anaconda/python.exe -B -I r2_window_check.py
No data files or third-party dependencies.
"""
from array import array
from decimal import Decimal, ROUND_CEILING, localcontext
from math import isqrt


def parameters(n):
    with localcontext() as ctx:
        ctx.prec = 55
        L = Decimal(n).ln()
        def up(x):
            v = int(x.to_integral_value(rounding=ROUND_CEILING))
            assert min(v-x, x-v+1) > Decimal('1e-45')
            return v
        return up(4*L), up(L**6/4096)


def sieve(limit):
    p = bytearray([1])*(limit+1)
    p[0] = p[1] = p[2] = 0
    p[4::2] = bytes((limit-4)//2+1)
    for i in range(3, isqrt(limit)+1, 2):
        if p[i]:
            p[i*i::2*i] = bytes((limit-i*i)//(2*i)+1)
    return p


def factors(p):
    v = array('Q', [0])*len(p)
    for r in range(3, len(p), 2):
        if p[r]:
            for n in range(r, len(p), 2*r):
                v[n] += r*r
    return v


DIG = 10**8


def bracket(n, v):
    """Direct use of all odd partitions, no primality decision on either end."""
    k, _ = parameters(n)
    scale = 10**105
    total = 0
    for a in range(3, n-2, 2):
        b = n-a
        num = v[a]*v[b]
        if num:
            total += pow(num, k)*scale//pow(n*b, 2*k)
    lo, hi = 0, DIG
    mult = pow(DIG, 2*k)
    while hi-lo > 1:
        j = (lo+hi)//2
        if pow(j, 2*k)*scale*n <= total*mult:
            lo = j
        else:
            hi = j
    while pow(hi, 2*k)*scale*n < (total+n//2)*mult:
        hi += 1
    assert 0 <= lo <= hi <= DIG
    return lo, hi


def test(n):
    k, h = parameters(n)
    flags = sieve(n+2*h)
    v = factors(flags)
    lower, upper = bracket(n, v)
    assert lower > 44*DIG//100
    sub = flags.copy()
    high = [q for q in range(n//2, n-2) if flags[q] and flags[n-q]]
    assert high
    for q in high:
        sub[q] = 0
        # Such a q has no larger odd multiple below n.
        v[q] = 0
    assert not any(sub[p] and sub[n-p] for p in range(3, n-2, 2))
    bot, top = bracket(n, v)
    assert top < 389*DIG//1000
    p_list = [p for p in range(3, n//25+1, 2) if flags[p]]
    band = [p for p in p_list if 50*p >= n]
    near = [p for p in p_list if 100*p <= n]
    before = after = certified = 0
    lowest = len(near)
    for j in range(1, h+1):
        M = n+2*j
        degree = 2*parameters(M)[0]
        before += sum(flags[M-p] for p in band)
        after += sum(sub[M-p] for p in band)
        hits = sum(sub[M-p] for p in near)
        lowest = min(lowest, hits)
        # T_sub(M) >= .99*(hits/M)^(1/degree). Use the upper bound
        # for T_sub(n) and clear denominators before comparing.
        certified += (hits*pow(99*DIG//100, degree) >
                      M*pow(top+56*DIG//100, degree))
    assert certified*100 > h
    print(f"N={n} k={k} H={h} removed={len(high)} "
          f"T=[{lower/DIG:.8f},{upper/DIG:.8f}] "
          f"deleted_T=[{bot/DIG:.8f},{top/DIG:.8f}]")
    print(f"  band before={before} after={after} min_near={lowest} "
          f"certified_jumps>0.56: {certified}/{h}")
    # No primes of the form 1 mod 211 can sum to any other class.
    potential = sum((n+2*j)%211 == 2 for j in range(1, h+1))
    assert potential <= (h+210)//211
    print(f"  class-1-mod-211: possible_jump_count<={potential}/{h}")


if __name__ == '__main__':
    for center in (100_000, 200_000, 1_000_000):
        test(center)
