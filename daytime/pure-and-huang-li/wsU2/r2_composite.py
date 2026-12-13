"""Direct common-composite sum for r2_composite.md. Standard library only."""

from functools import lru_cache
from math import fsum, gcd, isqrt, log, prod


def prime_flags(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[:2] = b"\0\0"
    for prime in range(2, isqrt(limit) + 1):
        if flags[prime]:
            flags[prime**2::prime] = bytes((limit - prime**2) // prime + 1)
    return flags


def coefficients(n, flags):
    # In this finite experiment the smoothing order is exactly two.
    assert max(2, int(log(n) / 32768)) == 2
    bound = isqrt(isqrt(n))
    primes = [p for p in range(2, bound + 1) if flags[p]]
    mobius = [1] * (bound + 1)
    for p in primes:
        for d in range(p, bound + 1, p):
            mobius[d] *= -1
        for d in range(p*p, bound + 1, p*p):
            mobius[d] = 0
    terms = []
    for d in range(1, bound + 1):
        if not mobius[d]:
            continue
        t = 3 * log(d) / log(n)
        phi = (1.0 if t <= 0.25 else
               1.0 - 8 * (t - 0.25)**2 if t <= 0.5 else
               8 * (0.75 - t)**2 if t < 0.75 else 0.0)
        terms.append((d, mobius[d] * phi, -mobius[d] * phi * t / 3))
    wheel = prod(primes)

    @lru_cache(None)
    def divisor_sum(g):
        return (fsum(a for d, a, b in terms if g % d == 0),
                fsum(b for d, a, b in terms if g % d == 0))

    # Count unordered pairs once, then apply the ordered multiplicity.
    # The common-composite statistic never samples a prime endpoint.
    c0 = c1 = c2 = 0.0
    for x in range(4, n // 2 + 1):
        y = n - x
        if flags[x] or flags[y]:
            continue
        a, b = divisor_sum(gcd(x, wheel))
        c, d = divisor_sum(gcd(y, wheel))
        scale = 1 if x == y else 2
        c0 += scale * a * c
        c1 += scale * (a * d + b * c)
        c2 += scale * b * d
    return c0, c1, c2


def singular_series(n, flags, base):
    out = base
    rest = n
    for p in range(2, isqrt(n) + 1):
        if flags[p] and rest % p == 0:
            if p != 2:
                out *= (p - 1) / (p - 2)
            while rest % p == 0:
                rest //= p
    if rest > 2:
        out *= (rest - 1) / (rest - 2)
    return out


def main():
    cases = [10**4, 10**5, 2**18, 10**6, 2**20, 5*10**6, 10**7]
    flags = prime_flags(max(cases))
    base = 2 * prod(1 - 1 / (p - 1)**2
                    for p in range(3, 10**6, 2) if flags[p])
    print("N,ordered_prime_pairs,X,C(0)/X,C(1)/X,C(1.5)/X,C(2)/X,C(1.5)/X-R/X+0.75")
    for n in cases:
        c0, c1, c2 = coefficients(n, flags)
        x = singular_series(n, flags, base) * n / log(n)**2
        values = [(c0 + t * c1 + t*t * c2) / x for t in (0, 1, 1.5, 2)]
        pairs = sum(flags[p] and flags[n-p] for p in range(2, n-1))
        error = values[2] - pairs / x + 0.75
        print(n, pairs, f"{x:.4f}", *(f"{v:.6f}" for v in values),
              f"{error:.6f}", sep=",", flush=True)


if __name__ == "__main__":
    main()
