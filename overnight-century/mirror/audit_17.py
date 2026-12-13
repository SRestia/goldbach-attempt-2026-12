"""Exact tests of the progression, cross gcd conditions and phase in mirror 17."""

from collections import Counter
from itertools import product
from math import gcd


def common_power_part(m, k):
    d = 1
    while (a := gcd(m, k)) > 1:
        d *= a
        m //= a
    return d


def check():
    counts = Counter()
    target = 2 * 101
    for u, m, k in product(range(1, 20), range(3, 100, 2), range(-15, 16)):
        mp = m + k * u
        if k == 0 or mp < 2 or gcd(u * m * mp, target) != 1 or gcd(u, m) != 1:
            continue
        d = common_power_part(m, k)
        g = gcd(m, mp)
        r, w, ell = mp // g, m // d, k // g
        assert g == gcd(m, k) and d % g == 0
        for v, s in product(range(3, 20, 2), range(1, 20, 2)):
            ok = gcd(m, v) == gcd(mp, s) == gcd(v, s) == 1
            combined = (
                gcd(u, d) == gcd(w, d) == gcd(v, d) == gcd(r, d // g) == 1
                and gcd(d * r * v, w * s) == 1
            )
            assert ok == combined
            if not ok:
                continue
            # Compute n0 by lifting the first progression directly.
            n1 = target * pow(m, -1, u * v) % (u * v)
            lift = ((target - mp * n1) // u * pow(mp * v, -1, s)) % s
            n0 = n1 + u * v * lift
            assert (m * n0 - target) % (u * v) == (mp * n0 - target) % (u * s) == 0
            j = (
                ell * d * pow(d * r * v, -1, w * s)
                + w * s * pow(u * v * w * s, -1, d)
            )
            lifted, rem = divmod(target * (1 - u * v * j), m)
            assert rem == 0 and (lifted - n0) % (u * v * s) == 0
            assert (k * lifted - target * v * j) % s == 0
            # Multiply (9) at frequency 1 by the common denominator m u v s.
            phase = target * (
                1 - ell * pow(d * r * v, -1, w * s) * d * u * v
                - pow(u * v * w * s, -1, d) * w * u * v * s
            )
            assert (m * n0 - phase) % (m * u * v * s) == 0
            counts["all"] += 1
            counts["mixed s=1"] += s == 1
            counts["negative k"] += k < 0
            counts["d>g"] += d > g
            counts["g>1"] += g > 1
            counts["gcd(u,vs)>1"] += gcd(u, v * s) > 1
            counts["gcd(m,s)>1"] += gcd(m, s) > 1
            counts["gcd(mp,v)>1"] += gcd(mp, v) > 1
    for key, value in counts.items():
        assert value > 0
        print(key, value)
    print("All checks passed.")


if __name__ == "__main__":
    check()
