"""Exact finite checks for r2_chord.md, using only the standard library."""
from bisect import bisect_right
from fractions import Fraction
from math import ceil, isqrt, log


def odd_primes(end):
    flag = bytearray([1]) * (end + 1)
    flag[:2] = b"\x00\x00"
    for p in range(2, isqrt(end) + 1):
        if flag[p]:
            flag[p * p::p] = bytes((end - p * p) // p + 1)
    flag[2] = 0
    return flag


def chord_span(n):
    return ((n // 2 - 1) // 2) * 2 + 1


def calculate(n, restricted):
    L = log(n)
    J = ceil(L**8 / 4096)
    end = max(2 * n, n + 2 * J)
    P = odd_primes(end)
    if restricted:
        for i in range(3, end + 1, 2):
            P[i] &= (i % 3 == 1)
    A = [i for i in range(3, end + 1, 2) if P[i]]

    def count(m):
        return sum(1 for i in range(3, m - 2) if not P[i] and not P[m - i])

    def drift(t):
        d = chord_span(t)
        return Fraction(2 * (bisect_right(A, t - 3) - bisect_right(A, t - d - 3)), d + 1)

    r = sum(P[n - a] for a in A if a <= n - 3)
    h = chord_span(n)
    diff = Fraction(h * count(n + 1) + count(n - h), h + 1) - count(n)
    assert diff + r == drift(n)

    # Each kernel value equals weight(i)/den; no floating-point subtraction.
    den = n**9
    s = (isqrt(n) - 1) // 2 * 2 + 1

    def weight(i):
        u = max(-i, i - n, 0)
        return (n**3 - u**3)**3 if u <= n else 0

    def boundary(m):
        total = 0
        for i in range(max(-n, m - 2 * n), m // 2 + 1):
            j = m - i
            if (i >= 3 and P[i]) or (j >= 3 and P[j]):
                total += (1 if i == j else 2) * weight(i) * weight(j)
        return total

    b = Fraction(2 * boundary(n) - boundary(n - s) - boundary(n + s), 2 * den**2)
    v = sum(weight(a) * (2 * weight(n - a) - weight(n - s - a) - weight(n + s - a))
            for a in A if a <= 2 * n)
    assert b + r == Fraction(v, den**2)

    # For A = 1 mod 3 all centers except 2 mod 3 have no pair.
    # Their exact chord drifts give a lower bound for H's right/left ratio.
    ratio = "--"
    if restricted and diff > 0:
        lower = sum(float(drift(t)) for t in range(n + 2, n + 2 * J + 1, 2) if t % 3 != 2)
        ratio = f"{L / log(L) * lower / J / float(diff):.5f}"
    tag = "mod3" if restricted else "all"
    print(f"{tag:4s} {n:8d} {J:9d} {r:7d} {L*float(diff+r):.6f} {L*float(b+r):.6f} {ratio}")


if __name__ == "__main__":
    kappa = 81 * sum(Fraction(a, b) for a, b in zip((1, -4, 6, -4, 1), (5, 8, 11, 14, 17)))
    print("kappa", kappa, float(kappa))
    print("set N J R L*chord_drift L*far_drift ratio_lower")
    for n in (10_000, 100_000, 262_144, 1_000_000, 1_048_576):
        for restricted in (False, True):
            calculate(n, restricted)
