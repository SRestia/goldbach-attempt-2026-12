"""Exact divisor observations on the genuine support N-m prime. No dependencies.

Run with python -B -I check_trades.py. A nonzero residual only indicates that
this particular greedy choice did not erase every pair.
"""
from bisect import bisect_right
from fractions import Fraction
from math import isqrt


def primes_table(n):
    flags = bytearray(b"\x01") * (n + 1)
    flags[:2] = b"\x00\x00"
    for i in range(2, isqrt(n) + 1):
        if flags[i]:
            flags[i * i::i] = bytes((n - i * i) // i + 1)
    return flags


def candidates(n, d, primes, support, center=None):
    if center is None:
        center = n
    assert d * d <= n * 4
    small = primes[:bisect_right(primes, d)]
    banks = [[] for _ in range(d + 1)]
    for u in range(3, d + 1, 2):
        if center % u == 0:
            continue
        for j in range(len(small), bisect_right(primes, n // u)):
            m = u * primes[j]
            if support[m]:
                banks[u].append(m)
    triples = []
    for i, a in enumerate(small[1:], 1):
        if a ** 3 >= n:
            break
        for j in range(max(i + 1, bisect_right(small, d // a)), len(small)):
            b = small[j]
            if a * b * b >= n:
                break
            for c in small[j + 1:bisect_right(small, n // (a * b))]:
                if support[a * b * c]:
                    triples.append((a, b, c))
    doubles = []
    for u in range(3, d + 1, 2):
        f = next(p for p in small if u % p == 0)
        start = bisect_right(small, max(f, d // f))
        for v in small[start:bisect_right(small, n // u)]:
            if support[u * v]:
                doubles.append((u, v))
    return banks, triples, doubles


def run(n, cutoffs):
    prime = primes_table(n)
    primes = [i for i in range(2, n) if prime[i]]
    support = prime[::-1]
    support[:2] = bytes(2)
    paired = [m for m in primes if support[m]]
    for d, caps in cutoffs:
        banks, triples, doubles = candidates(n, d, primes, support)
        original = [sum(support[::j]) for j in range(1, d + 1)]
        print(f"N={n} D={d} total={original[0]} ordered={len(paired)} "
              f"candidates={len(triples)},{len(doubles)}")
        for cap in caps:
            available = [bank * (cap - 1) for bank in banks]
            w = support.copy()
            big = [m for m in paired if m > d]
            taken = [0, 0, 0]

            def shift(m, parts):
                if any(not available[r] for r in parts) or len(big) < len(parts) - 1:
                    return
                assert w[m] == 1
                w[m] = 0
                for r in parts:
                    w[available[r].pop()] += 1
                for _ in range(len(parts) - 1):
                    w[big.pop()] = 0
                taken[len(parts) - 1] += 1

            for m in paired:
                if m <= d:
                    shift(m, (m,))
            for a, b, c in triples:
                shift(a * b * c, (a, b, c))
            for u, v in doubles:
                shift(u * v, (u, v))
            # Direct verification, separate from the combinatorial construction.
            residual = sum(w[m] for m in primes)
            assert residual == len(paired) - taken[0] - taken[1] - 2 * taken[2]
            assert sum(w) == sum(w[n - p] for p in primes)
            assert max(w) <= cap
            observed = [sum(w[::j]) for j in range(1, d + 1)]
            assert observed == original
            print(f"  cap={cap} small={taken[0]} triple={taken[2]} "
                  f"double={taken[1]} residual={residual} max={max(w)} "
                  f"divisor_mismatches=0 first_moment_change="
                  f"{sum((n-p)*(w[n-p]-support[n-p]) for p in primes)}")


if __name__ == "__main__":
    t = Fraction(11, 13)
    bound = Fraction(8, 9) * (t**2 - t**3/3 + t**4/6 - t**5/15)
    assert bound > Fraction(1, 2)
    print("Short interval integral lower bound", bound, float(bound))
    run(10**6, [(1000, (3, 5, 10))])
    run(10**7, [(3162, (2, 3, 4, 5, 8)), (3600, (3, 5, 8, 16))])
