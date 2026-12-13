"""Exact finite checks for the frequency partition in paths/02, using integer test weights."""

from collections import defaultdict
from math import gcd, isqrt
from fractions import Fraction


def is_prime(x):
    return x >= 2 and all(x % j != 0 for j in range(2, isqrt(x) + 1))


def run(N, A, T):
    assert 2 * A * A * T < N
    M = (N - 1) // T
    primes = [p for p in range(A + 1, T + 1) if is_prime(p) and gcd(p, N) == 1]
    labels = [a for a in range(1, A + 1) if gcd(a, N) == 1]
    rows = defaultdict(list)
    counts = defaultdict(int)
    ratios = defaultdict(int)
    direct = defaultdict(int)
    dual = defaultdict(int)
    for a in labels:
        for b in labels:
            ratios[Fraction(a, b)] += 1
    for m in range(1, M + 1):
        if gcd(m, N) != 1:
            continue
        for p in primes:
            x = N - m * p
            counts[x] += 1
            for a in labels:
                X = a * x
                rows[X % N].append((m, p, a, X))
                direct[X] += 1
                dual[Fraction(x, a)] += 1
    val = sum(n * n for n in direct.values())
    assert val == sum(n * n for n in dual.values())
    packets = {}
    coeffs = defaultdict(int)
    summands = set()
    exact = 0
    for n, row in rows.items():
        inv_n = pow(n, -1, N)
        for m, p, a, X in row:
            for r, s, b, Y in row:
                if X == Y:
                    exact += 1
                    continue
                assert (Y - X) % N == 0
                freq = inv_n * ((Y - X) // N) % N
                assert freq
                key = m, r, freq
                data = p, s, Fraction(a, b)
                assert packets.setdefault(key, data) == data
                coeffs[key] += 1
                summands.add((m, r, *data))
    assert val == exact
    variance = sum(n * n for n in coeffs.values())
    assert variance == sum(ratios[t[-1]] ** 2 for t in summands)
    bound = sum(n * n for n in counts.values()) * sum(n * n for n in ratios.values())
    assert variance <= bound
    print(f"N={N} A={A} T={T} M={M} labels={len(labels)} prime_endpoints={len(primes)} "
          f"Q={val} frequencies={len(packets)} variance={variance} upper={bound}")


for params in [(5002, 5, 97), (30022, 9, 167), (50008, 13, 139), (65536, 11, 251)]:
    run(*params)
