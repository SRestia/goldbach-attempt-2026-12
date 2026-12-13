"""Finite exact tests of mirror 19, including powers in both moduli."""

from collections import Counter
from functools import cache
from math import gcd, lcm
from random import Random


@cache
def factors(n):
    return [x for x in range(1, n + 1) if n % x == 0]


@cache
def phi(n):
    return sum(gcd(a, n) == 1 for a in range(n))


@cache
def mu(n):
    return 1 if n == 1 else -sum(mu(x) for x in factors(n)[:-1])


@cache
def cr(q, z):
    return sum(s * mu(q // s) for s in factors(gcd(z, q)))


def main():
    rng = Random(20261213)
    target = 2 * 101
    cnt = Counter()
    for _ in range(32000):
        u, m, v, vp = [2 * rng.randrange(1, 24) + 1 for j in range(4)]
        cut = rng.randrange(1, 14)
        k = 2 * rng.randrange(-8, 9)
        mp = m + k * u
        if mp < 2 or k == 0 or gcd(m, u * v) != 1 or gcd(mp, vp) != 1:
            continue
        n0 = target * pow(m, -1, u) % u
        x0 = (m * n0 - target) // u
        xp0 = (mp * n0 - target) // u
        assert mp * x0 - m * xp0 == -k * target
        period = lcm(v, vp)
        common = gcd(v, vp)
        vv = [e for e in factors(v) if e <= cut]
        ww = [e for e in factors(vp) if e <= cut]
        low_low = high_high = cc = low_high = high_low = 0
        for t in range(period):
            x, xp = x0 + m * t, xp0 + mp * t
            a = sum(cr(e, x % e) for e in vv)
            b = sum(cr(e, xp % e) for e in ww)
            high_a = v * (x % v == 0) - a
            high_b = vp * (xp % vp == 0) - b
            low_low += a * b
            high_high += high_a * high_b
            cc += (a + high_a) * (b + high_b)
            low_high += a * high_b
            high_low += high_a * b
        assert low_high == high_low == 0
        assert low_low == period * sum(cr(e, k % e) for e in factors(common) if e <= cut)
        assert high_high == period * sum(cr(e, k % e) for e in factors(common) if e > cut)
        assert cc == period * common * (k % common == 0)
        cnt["periods"] += 1
        cnt["gcd larger than cutoff"] += common > cut
        cnt["nonzero high-high"] += high_high != 0
        cnt["opposite nonzero terms"] += high_high != 0 and cc == 0
        cnt["u and both moduli share a prime"] += gcd(u, common) > 1

    for u in range(1, 34):
        for v in range(1, 65):
            for n in range(1, 41):
                if gcd(n, u) > 1:
                    continue
                total = sum(
                    cr(e, n % e) * mu(e) * (phi(v) // phi(e))
                    for e in factors(v)
                    if gcd(e, u) == 1
                )
                assert total * phi(u * v) == v * phi(u) * phi(v) * (gcd(n, v) == 1)
                cnt["unit main term"] += 1
    for name, count in cnt.items():
        assert count > 0
        print(name, count)
    print("All checks passed.")


if __name__ == "__main__":
    main()
