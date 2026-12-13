"""Finite identity checks for mirror 13--15, using exact integer arithmetic."""

from fractions import Fraction
from functools import lru_cache
from math import gcd, lcm


@lru_cache(maxsize=None)
def divisors(n):
    return tuple(j for j in range(1, n + 1) if n % j == 0)


@lru_cache(maxsize=None)
def mobius(n):
    if n == 1:
        return 1
    return -sum(mobius(j) for j in divisors(n) if j != n)


@lru_cache(maxsize=None)
def euler(n):
    return sum(gcd(j, n) == 1 for j in range(1, n + 1))


@lru_cache(maxsize=None)
def ramanujan(d, x):
    return sum(j * mobius(d // j) for j in divisors(gcd(d, x)))


def check_shift():
    checked = shared = negative = 0
    for N in (28, 54, 88, 110, 144, 210):
        primes = [p for p in (3, 5, 7, 11, 13, 17) if gcd(p, N) == 1]
        for a in primes:
            for b in primes:
                if a == b:
                    continue
                for h in range(-7, N // max(a, b) + 1):
                    if gcd(h, N) > 1 or min(N - a * h, N - b * h) <= 0:
                        continue
                    for D1 in divisors(N - a * h):
                        for D2 in divisors(N - b * h):
                            v = (N - a * h) // D1
                            y = (N - b * h) // D2
                            G = gcd(D1, D2)
                            assert (b - a) % G == 0 and gcd(G, N) == 1
                            for m in divisors(D1):
                                for n in divisors(D2):
                                    gm, gn = gcd(G, m), gcd(G, n)
                                    u, x = D1 // m, D2 // n
                                    assert u % (G // gm) == x % (G // gn) == 0
                                    u1, x1 = u // (G // gm), x // (G // gn)
                                    s, t = b * m // gm, a * n // gn
                                    shift = N * (b - a) // G
                                    assert s * u1 * v - t * x1 * y == shift
                                    assert gcd(s * u1, t * x1) == 1
                                    assert gcd(s * t, shift) <= gcd(m * n, b - a)
                                    assert a * b * D1 * D2 == G * G * s * u1 * t * x1
                                    checked += 1
                                    shared += G > 1
                                    negative += h < 0
    print("shift tuples", checked, "shared divisor", shared, "negative h", negative)


def check_projection():
    checked = 0
    for N in (6, 10, 12, 14, 18):
        for a, b in ((1, 1), (5, 7), (7, 5), (11, 13), (3, 4)):
            for x in range(1, 15):
                for d in range(1, 15):
                    if gcd(x, a * N) != 1 or gcd(d, b * N) != 1:
                        continue
                    length = lcm(x, d, N)
                    cross = energy = 0
                    for h in range(length):
                        if gcd(h, N) != 1:
                            continue
                        B = ramanujan(d, (N - b * h) % d)
                        cross += (int((N - a * h) % x == 0) * B)
                        energy += ramanujan(x, (N - a * h) % x) * B
                    expected = euler(N) * ramanujan(d, a - b)
                    assert cross * N * x == length * (x % d == 0) * expected
                    assert energy * N == length * (x == d) * expected
                    checked += 1
    print("periodic projections", checked)


def check_local():
    checked = 0
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 31):
        for N in (1, 2, 3, 5, 30):
            for a in (1, 2):
                for m in (1, 2, p):
                    if gcd(N * a, p) > 1:
                        continue
                    total = hit = 0
                    for u in range(p):
                        for v in range(p):
                            h = (N - m * u * v) * pow(a, -1, p) % p
                            if h:
                                total += 1
                                hit += (u * v % p == 0)
                    assert Fraction(total, p * (p - 1)) == 1 + Fraction(gcd(m, p), p * (p - 1))
                    if gcd(m, p) == 1:
                        assert Fraction(hit, total) == Fraction(2 * p - 1, p * p - p + 1)
                        assert Fraction(total - hit, p * (p - 1)) == 1 - Fraction(2, p)
                    checked += 1
    print("local densities", checked)


if __name__ == "__main__":
    check_shift()
    check_projection()
    check_local()
