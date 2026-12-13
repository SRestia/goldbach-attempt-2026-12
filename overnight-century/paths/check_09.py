"""K6 与主稿 07 (46)、(49) 的整数核验。"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import ceil, gcd, prod


def prime_divisors(n):
    p = 2
    while p * p <= n:
        if n % p == 0:
            yield p
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        yield n


def local_checks():
    cases = 0
    for N in range(2, 32, 2):
        ps = list(prime_divisors(N))
        for d in range(2, 22):
            if gcd(d, N) > 1:
                continue
            for r, s in product(range(1, 14), range(1, 12)):
                if gcd(r, N) > 1:
                    continue
                mod = r * s
                periods = Counter((q*d) % mod for q in range(mod*N) if gcd(q, N) == 1)
                g = gcd(s, d)
                for b in range(s):
                    expected = Fraction(g, mod)
                    if gcd(r, d) > 1 or (r*b-N) % g or gcd(b, gcd(N, s)) > 1:
                        expected = Fraction(0)
                    for p in ps:
                        if s % p:
                            expected *= Fraction(p-1, p)
                    assert expected * mod * N == periods[(N-r*b) % mod]
                    cases += 1
    print("K6 periods", cases)


def root_checks():
    primes = [23, 19, 17, 13, 11, 7, 5, 3, 2]
    cases = 0
    endpoints = 0
    for types in product(range(3), repeat=len(primes)):
        # 每个素数分别取不出现、未标记、标记。标记位置可任意。
        rows = [(p, t) for p, t in zip(primes, types) if t]
        if not rows:
            continue
        p, kind = zip(*rows)
        indices = [i for i, t in enumerate(kind) if t == 2]
        a = prod(p[i] for i in indices)
        d = prod(p)
        u = d // a
        full = [Fraction(p[0]**2, d)]
        full += [Fraction(prod(p[:j+1])*p[j]**2, d) for j in range(1, len(p), 2)]
        T = max(Fraction(1), *full)
        coeffs = {}
        first = tuple((2 if i == 0 else 0) - 1 for i in indices)
        coeffs[first] = Fraction(1 if kind[0] == 2 else p[0]**2, u)
        for j in range(1, len(p), 2):
            vec = tuple(2 if i == j else (-1 if i > j else 0) for i in indices)
            ratio = Fraction(1 if kind[j] == 2 else p[j]**2,
                             prod(p[i] for i in range(j+1, len(p)) if kind[i] == 1))
            coeffs[vec] = max(coeffs.get(vec, Fraction(0)), ratio)
        K = len(indices)
        assert len(coeffs) <= 2*K + 2
        compressed = [v * prod(Fraction(p[i])**w for i, w in zip(indices, vec))
                      for vec, v in coeffs.items()]
        assert T == max(Fraction(1), *compressed)
        q = ceil(T)
        for i in range(len(p)):
            assert p[i] <= q * prod(p[i+1:])
        for candidate in {max(1, q-1), q, q+1}:
            assert all(candidate >= t for t in full) == all(candidate >= t for t in compressed)
            endpoints += 1
        cases += 1
    print("Root 07 sorted positions", cases)
    print("Root 07 admission endpoints", endpoints)


def label_checks():
    # 用小分组验证先选四色类，再选同带最大一枚，允许商重复。
    groups = [[2, 3], [5, 7], [11, 13], [17, 19], [23, 29],
              [31, 37], [41, 43], [47, 53], [59, 61]]
    K = 2
    cases = 0
    for pattern in product(range(3), repeat=len(groups)):
        ps = [groups[i][:k] for i, k in enumerate(pattern)]
        for squarefree in (False, True):
            factors = [v[:] if squarefree else v + v[-1:] for v in ps]
            colors = [[i for i, g in enumerate(factors) if g and i % 4 == c]
                      for c in range(4)]
            useful = [color for color in colors if len(color) >= K]
            if not useful:
                assert sum(bool(g) for g in factors) < 4*K
                continue
            taps = useful[0][:K]
            a = [max(factors[i]) for i in taps]
            for i, p in zip(taps, a):
                factors[i].remove(p)
                if squarefree:
                    assert all(x < p for x in factors[i])
                else:
                    assert all(x <= p for x in factors[i])
            flags = [bool(g) or i in taps for i, g in enumerate(factors)]
            assert flags == [bool(k) for k in pattern]
            recovered = [[i for i, hit in enumerate(flags) if hit and i % 4 == c]
                         for c in range(4)]
            assert taps == next(t for t in recovered if len(t) >= K)[:K]
            cases += 1
    print("Root 07 color and largest-label choices", cases)


if __name__ == "__main__":
    local_checks()
    root_checks()
    label_checks()
