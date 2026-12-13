"""Exact finite checks for the two divisor splits. Run with Python 3.10+.

Every tuple (p,r) denotes log(p) log(r), with p <= r.  Integers are
the only coefficients.  No approximation to a logarithm is used.
"""

from collections import Counter
from functools import cache


@cache
def factors(n):
    powers = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            powers[p] = powers.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        powers[n] = 1
    return powers


@cache
def mu(n):
    f = factors(n)
    return 0 if any(a > 1 for a in f.values()) else (-1) ** len(f)


@cache
def mangoldt_base(n):
    f = factors(n)
    return next(iter(f)) if len(f) == 1 else 0


@cache
def divisors(m):
    return tuple(d for d in range(1, m + 1) if m % d == 0)


def add(poly, p, x, c):
    """Add c log(p) log(x)."""
    if p and c:
        for r, exponent in factors(x).items():
            poly[min(p, r), max(p, r)] += c * exponent


def check(N, twice_cut):
    # Both checks use a half-integer cut.  They are independent splits.
    original, moving, uncut = Counter(), Counter(), Counter()
    weighted, alternate = Counter(), Counter()
    extra = []
    for n in range(2, N):
        p, m = mangoldt_base(n), N - n
        if not p:
            continue
        if mu(m) and mangoldt_base(m):
            add(weighted, p, mangoldt_base(m), 1)
        for d in divisors(m):
            if 2 * d > twice_cut:
                add(original, p, d, -mu(m) ** 2 * mu(d))

    # Huang-Li (18) with and without the strict moving cutoff.
    for k in range(1, (2 * (N - 1) - 1) // twice_cut + 1):
        for n in range(N - k, 0, -k):
            p, m = mangoldt_base(n), N - n
            c = -mu(k) * mu(m)
            add(uncut, p, m // k, c)
            if 2 * n < 2 * N - twice_cut * k:
                add(moving, p, m // k, c)
            elif c and p and m // k > 1:
                extra.append((k, n))
    assert original == moving, (N, twice_cut, original, moving)

    # Independent split of Lambda(m) = sum_{dk=m} mu(d) log k at k=K.
    for k in range(1, twice_cut // 2 + 1):
        for n in range(N - k, 0, -k):
            add(alternate, mangoldt_base(n), k, mu(k) * mu(N - n))
    for d in range(1, (2 * N - 1) // twice_cut + 1):
        for n in range(N - d, 0, -d):
            m = N - n
            if 2 * m > twice_cut * d:
                add(alternate, mangoldt_base(n), m // d, mu(d) * mu(m) ** 2)
    assert weighted == alternate, (N, twice_cut, weighted, alternate)
    if (N, twice_cut) == (10, 4):
        uncut.subtract(original)
        assert uncut == Counter({(2, 2): 2})
        assert extra == [(1, 8), (3, 4)]
        print("N=10, alpha=2: extra (k,n) =", extra, "difference = 2 log(2)^2")


if __name__ == "__main__":
    count = 0
    for N in range(4, 201, 2):
        for twice_cut in range(3, 2 * N):
            check(N, twice_cut)
            count += 1
    print("Checks passed for both identities:", count, "parameter pairs each.")
