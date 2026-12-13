"""08A、08D、08E 的有限恒等式核验，全部使用整数。

不对渐近估计及其误差常数作数值推断。
"""
from collections import Counter
from itertools import product
from math import gcd, lcm, prod
from random import Random


def divisors(t):
    return [v for v in range(1, t + 1) if t % v == 0]


def prime_divisors(t):
    return [p for p in divisors(t) if len(divisors(p)) == 2]


def mobius(t):
    primes = prime_divisors(t)
    return (-1) ** len(primes) if prod(primes) == t else 0


def allowed_count(s, N):
    return sum(gcd(b, gcd(s, N)) == 1 for b in range(s))


def matrix_counts():
    total = 0
    for p in (2, 3, 5, 7, 11, 13):
        by_det = [[] for _ in range(p)]
        for d, e, r, q in product(range(p), repeat=4):
            if d or e:
                by_det[(d * q + e * r) % p].append((d, e, r, q))
        for n, rows in enumerate(by_det):
            assert len(rows) == p * (p**2 - 1)
            total += len(rows)
            if n == 0:
                ratios = Counter()
                nonzero_ratios = Counter()
                for d, e, r, q in rows:
                    bad = [c for c in range(p)
                           if (c*d-r) % p == (c*e+q) % p == 0]
                    assert len(bad) == 1
                    c, = bad
                    ratios[c] += 1
                    if r or q:
                        assert c != 0
                        nonzero_ratios[c] += 1
                assert ratios == Counter({c: p**2-1 for c in range(p)})
                assert nonzero_ratios == Counter({c: p**2-1 for c in range(1, p)})
            else:
                hits = Counter()
                for d, e, r, q in rows:
                    bad = [c for c in range(p) if (q+c*e) % p == 0]
                    assert len(bad) <= 1
                    hits.update(bad)
                assert all(hits[c] * (p+1) == len(rows) for c in range(p))
    print("J4-J6 matrix counts", total)


def shear_checks():
    total = 0
    for N in range(12, 133, 2):
        for d, e in product(range(2, 18), repeat=2):
            if gcd(d * e, N) != 1:
                continue
            for r in range(1, N // e + 1):
                if (N - e*r) % d:
                    continue
                q = (N-e*r) // d
                assert gcd(q, N) == gcd(r, N)
                assert gcd(d, e) == 1
                assert r % d == N * pow(e, -1, d) % d
                for c in range(2, 20):
                    U, s = q+c*e, c*d-r
                    assert d*U-e*s == N
                    if gcd(s, N) != 1:
                        continue
                    assert gcd(U, N) == 1
                    for b in divisors(N):
                        assert (r % b == 0) == (gcd(c, b) == 1 and (s-c*d) % b == 0)
                        total += 1
    print("J1 and J21 congruences", total)


def projection_checks():
    # Fq 存为样本大小倍的投影。取随机样本，不假设样本中低模类均匀。
    rng = Random(81206)
    total = 0
    for N, Q in product((1, 6, 10, 35, 210), (4, 6, 8, 10)):
        M = lcm(*range(1, Q+1))
        model = [x for x in range(M) if gcd(x, gcd(N, M)) == 1]
        samples = {n: rng.randrange(-5, 6)
                   for n in range(11, 52) if gcd(n, N) == 1}
        K = {}
        for s in range(1, Q+1):
            frequency = Counter()
            for n, a in samples.items():
                frequency[n % s] += a
            phi = allowed_count(s, N)
            K[s] = [phi * frequency[x % s] for x in model]
        F = {}
        for q in range(1, Q+1):
            coef = [(s, mobius(q // s)) for s in divisors(q)]
            F[q] = [sum(mu * K[s][i] for s, mu in coef)
                    for i in range(len(model))]
        for q in range(1, Q+1):
            for r in range(1, q):
                assert sum(a*b for a, b in zip(F[q], F[r])) == 0
                total += 1
        projection = [sum(F[q][i] for q in range(1, Q+1))
                      for i in range(len(model))]
        for v in range(1, Q+1):
            for b in range(v):
                lhs = sum(y for x, y in zip(model, projection) if x % v == b)
                rhs = sum(y for n, y in samples.items() if n % v == b)
                assert lhs == len(model)*rhs
                total += 1
    print("J14-J18 orthogonality and reproduction", total)


def zero_frequency_checks():
    total = 0
    for N in range(2, 60, 2):
        for d in range(2, 20):
            if gcd(d, N) > 1:
                continue
            for e in range(2, 26):
                if gcd(e, N*d) > 1:
                    continue
                # 以下使用整个长度为 2 d N 的周期。允许负 r。
                rs = range(-d*N, d*N)
                exact = sum((N-e*r) % d == 0 and gcd(r, N) == 1 for r in rs)
                assert exact * d * N == len(rs) * allowed_count(N, N)
                total += 1
    print("J22 complete periods", total)


if __name__ == "__main__":
    matrix_counts()
    shear_checks()
    projection_checks()
    zero_frequency_checks()
