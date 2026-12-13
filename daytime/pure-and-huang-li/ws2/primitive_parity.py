"""Exact experiments on the parities of primitive unordered factor pairs.

Run locally with Python -B.  This script only writes its results to standard output.
"""
from __future__ import annotations

import argparse
import json
from collections import Counter
from math import gcd, isqrt

import numpy as np


def primitive_mask(limit: int) -> tuple[np.ndarray, int]:
    # For every a < b, XOR the number of squarefree k dividing both a and b.
    # The XOR is 1 exactly when gcd(a,b)=1.  There is no primality input.
    d = isqrt(limit)
    squarefree = bytearray([1]) * (d + 1)
    for j in range(2, isqrt(d) + 1):
        for k in range(j * j, d + 1, j * j):
            squarefree[k] = 0
    u = np.zeros(limit + 1, dtype=np.uint8)
    for k in range(1, d + 1):
        if squarefree[k]:
            for a in range(k, d + 1, k):
                u[a * (a + k)::a * k] ^= 1
    before = int(u.sum())
    for b in range(2, d + 1):
        t = b * b
        while t <= limit:
            u[t] = 0
            t *= b
    return u, before - int(u.sum())


def ordinary_sieve(limit: int) -> np.ndarray:
    a = np.ones(limit + 1, dtype=np.uint8)
    a[:2] = 0
    for p in range(2, isqrt(limit) + 1):
        if a[p]:
            a[p*p::p] = 0
    return a


def as_bits(v: np.ndarray) -> int:
    return int.from_bytes(np.packbits(v, bitorder="little").tobytes(), "little")


def get_pairs(bits: int, reverse: int, size: int, n: int) -> int:
    # Bit j corresponds to a pair with 2*j+1 <= n/2.  Diagonal pairs occur once.
    t = n // 2
    return (bits & (reverse >> (size - t))) & ((1 << ((t + 1) // 2)) - 1)


def phi(m: int) -> int:
    return sum(gcd(m, i) == 1 for i in range(1, m + 1))


def ones(w: int):
    while w:
        t = w & -w
        yield t.bit_length() - 1
        w -= t


def vector(j: int, m: int) -> int:
    return sum(1 << (k * (k - 1) // 2 + j % k) for k in range(1, m + 1))


def local_dimension(n: int, m: int) -> int:
    """Bound after restricting to pairs with both primes > m."""
    total = 0
    for modulus in range(1, m + 1):
        u, prod = modulus, 1
        for p in range(2, modulus+1):
            if u % p:
                continue
            exponent = 0
            while u % p == 0:
                exponent += 1
                u //= p
            c = 2 if p == 2 else p - 1 - int(n % p != 0)
            prod *= c - 1 if exponent == 1 else c * (p - 1) * p**(exponent - 2)
        total += prod
    return total


def erase_syndromes(n: int, pairs: int, m: int) -> dict:
    # Basis insertion, tracking the original columns used by every pivot.
    # A diagonal pair may not be deleted by changing a prime > n/2.
    assert n % 4 == 0 and n >= 8
    pivots = {}
    total = 0
    for j in ones(pairs):
        v = vector(j, m)
        total ^= v
        used = {j}
        while v:
            i = v.bit_length() - 1
            if i not in pivots:
                pivots[i] = (v, used)
                break
            v ^= pivots[i][0]
            used ^= pivots[i][1]
    drop = set()
    while total:
        i = total.bit_length() - 1
        total ^= pivots[i][0]
        drop ^= pivots[i][1]
    keep = pairs ^ sum(1 << j for j in drop)
    rank_limit = sum(phi(k) for k in range(1, m + 1))
    assert len(drop) <= len(pivots) <= rank_limit
    restricted = local_dimension(n, m)
    exceptions = [2*j + 1 for j in ones(pairs) if 2*j + 1 <= m]
    assert len(pivots) <= restricted + len(exceptions)
    for k in range(1, m + 1):
        counts = Counter(j % k for j in ones(keep))
        assert all(v % 2 == 0 for v in counts.values())
    deleted = sorted(n - (2*j+1) for j in drop)
    assert all(p > n // 2 for p in deleted)
    return dict(N=n, M=m, rank_bound=rank_limit, rank=len(pivots),
                restricted_bound=restricted, exceptional_small_primes=exceptions,
                before=pairs.bit_count(), after=keep.bit_count(),
                removed_large_primes=deleted)


def main(limit: int, m_max: int) -> dict:
    assert limit >= 16 and limit % 4 == 0
    u, powers = primitive_mask(limit)
    assert np.array_equal(u, ordinary_sieve(limit))
    odds = u[1::2]
    size = len(odds)
    bits, reverse = as_bits(odds), as_bits(odds[::-1])
    masks = {}
    counts = Counter()
    last = {}
    first = {}
    total_pairs = 0
    no_pair = []
    undetected = []
    for n in range(6, limit + 1, 2):
        pairs = get_pairs(bits, reverse, size, n)
        if n <= 4096:
            ps = [p for p in range(3, n//2+1, 2) if u[p] and u[n-p]]
            assert ps == [2*j+1 for j in ones(pairs)]
        if not pairs:
            no_pair.append(n)
            continue
        total_pairs += pairs.bit_count()
        for m in range(1, m_max + 1):
            if m not in masks:
                base = ((1 << (m * ((size + m - 1) // m))) - 1) // ((1 << m) - 1)
                masks[m] = [base << i for i in range(m)]
            if any((pairs & r).bit_count() % 2 for r in masks[m]):
                counts[m] += 1
                first.setdefault(m, n)
                last[m] = n
                break
        else:
            undetected.append(n)
    assert sum(counts.values()) + len(undetected) + len(no_pair) == limit // 2 - 2
    hardest = max(counts)
    example = last[hardest]
    js = list(ones(get_pairs(bits, reverse, size, example)))
    checks = [[sum(j % k == r for j in js) for r in range(k)]
              for k in range(1, hardest + 1)]
    return dict(min_even=6, max_even=limit, max_modulus_tested=m_max,
                primitive_mask_sum=int(u.sum()), removed_powers=powers,
                tested_centers=limit//2-2, total_unordered_pairs=total_pairs,
                empty_centers=no_pair, positive_but_undetected=undetected,
                histogram=dict(sorted(counts.items())), first=first, last=last,
                example_N=example, example_counts=checks,
                erasure=erase_syndromes(limit, get_pairs(bits, reverse, size, limit), 16))


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--limit", type=int, default=1 << 20)
    cli.add_argument("--max-modulus", type=int, default=32)
    args = cli.parse_args()
    print(json.dumps(main(args.limit, args.max_modulus), indent=2))
