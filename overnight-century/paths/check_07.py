"""07A–C 的有限计数核查。仅使用整数与有理数，不涉及渐近估计。"""

from fractions import Fraction as F
from itertools import combinations, product
from math import factorial, gcd, prod


def phi(n):
    return sum(gcd(a, n) == 1 for a in range(n))


def check_crt():
    cases = points = 0
    for S, u in product((1, 2, 3, 6, 10, 15), range(1, 41)):
        S0, S1 = gcd(S, u), S // gcd(S, u)
        mod = u * S0
        inv = pow(S1, -1, mod)
        for H in range(1, 25):
            if gcd(S, H) > 1:
                continue
            for y in range(S):
                if gcd(y, S0) > 1:
                    continue
                matrix = next(
                    (z0, t0) for z0, t0 in product(range(S), repeat=2)
                    if (u * t0 - y * z0 - H) % S == 0
                )
                z0, t0 = matrix
                # 加首列的倍数，覆盖更多补列类。
                z0, t0 = (z0 + H * u) % S, (t0 + H * y) % S
                classes = set()
                for w in range(u):
                    W = y + S * w
                    if gcd(W, u) > 1:
                        continue
                    n = (((u * t0 - H - y * z0) // S - z0 * w)
                         * pow(W, -1, u)) % u
                    z = z0 + S * n
                    assert (H + W * z - u * t0) % (u * S) == 0
                    iW = pow(W, -1, mod)
                    assert (z - (u * t0 - H) * iW) % mod == 0
                    for a, b in ((1, 0), (0, 1), (-3, 7)):
                        left = S0 * (a * w + b * n)
                        right = inv * (a * (W - y) + b * ((u * t0 - H) * iW - z0))
                        assert (left - right) % mod == 0
                    assert W % mod not in classes
                    classes.add(W % mod)
                    points += 1
                assert len(classes) == phi(u) * S0 // phi(S0)
                cases += 1
    print(f"B5 CRT graphs {cases}, points {points}")


def check_lattices():
    cases = pairs = 0
    for N in range(1, 51):
        hnf = [(a, b, N // a) for a in range(1, N + 1) if N % a == 0
               for b in range(a)]
        for u, v in product(range(1, 11), repeat=2):
            g = gcd(u, v)
            roots = set()
            for a, b, c in hnf:
                if v % c or (u - b * (v // c)) % a:
                    continue
                if gcd((u - b * (v // c)) // a, v // c) == 1:
                    roots.add((a, b, c))
            assert len(roots) == (g if N % g == 0 else 0)
            cases += 1
            if not roots:
                continue
            x, y, H = u // g, v // g, N // g
            for small_row in (1, 2):
                if small_row == 1:
                    z = (-H * pow(y, -1, x)) % x
                    t = (H + y * z) // x
                    r = F(z, x)
                else:
                    t = (H * pow(x, -1, y)) % y
                    z = (x * t - H) // y
                    r = F(t, y)
                unused = roots.copy()
                for i in range(g):
                    Z, T = z + i * x, t + i * y
                    assert u * T - v * Z == N
                    rho = (r + i) / g - (small_row == 2) * F(N, u * v)
                    assert F(Z, u) == rho and F(T, v) == rho + F(N, u * v)
                    matches = {(a, b, c) for a, b, c in roots if
                               T % c == 0 and (Z - b * (T // c)) % a == 0}
                    assert len(matches) == 1 and matches <= unused
                    unused -= matches
                    pairs += 1
                assert not unused
    print(f"B2/B6 HNF base points {cases}, oriented bases {pairs}")


def check_lists():
    bands = ((2, 3, 5, 7, 11), (13, 17, 19, 23, 29))
    V = [sum(F(1, p) for p in band) for band in bands]
    cases = 0
    for J in (1, 2, 3):
        C2 = prod(factorial(J + 1) / vi ** (J + 1) for vi in V)
        norm = prod(1 / ((J + 1) * vi) for vi in V)
        for a, b in product(product(*bands), repeat=2):
            if any(x == y for x, y in zip(a, b)):
                continue
            allowed = [[p for p in band if p not in (x, y)]
                       for band, x, y in zip(bands, a, b)]
            shared = [list(combinations(ps, J)) for ps in allowed]
            total = C2 * norm * sum(F(1, prod(map(prod, ds)))
                                    for ds in product(*shared))
            # 有放回独立抽样的合格概率，用有序元组直接计算。
            prob = prod(sum(prod(1 / (vi * p) for p in ls)
                            for ls in product(ps, repeat=J) if len(set(ls)) == J)
                        for ps, vi in zip(allowed, V))
            assert total == prob / prod(vi**2 for vi in V)
            cases += 1
    print(f"C9 list normalization cases {cases}")


def check_marks():
    bands = ((2, 3, 5), (7, 11), (13, 17), (19, 23))
    primes = sum(bands, ())
    cases = 0
    for flags in product((0, 1, 2), repeat=len(primes)):
        # 0 表示未出现，1 表示在 k 中，2 表示在 q 中。
        k = prod(p for p, fl in zip(primes, flags) if fl == 1)
        hits = [[p for p in band if k % p == 0] for band in bands]
        for K in range(1, len(bands) + 1):
            total = 0
            for labels in combinations(range(len(bands)), K):
                for choice in product(*(hits[i] for i in labels)):
                    b = k // prod(choice)
                    omega = [sum(b % p == 0 for p in band) for band in bands]
                    if any(omega[i] for i in range(max(labels)) if i not in labels):
                        continue
                    mu_qb = (-1)**(sum(fl != 0 for fl in flags) - K)
                    total += (-1)**K * mu_qb * prod(F(1, 1 + omega[i])
                                                     for i in labels)
            assert total == ((sum(map(bool, hits)) >= K)
                             * (-1)**sum(fl != 0 for fl in flags))
            cases += 1
    print(f"C1 marked divisor identities {cases}")


if __name__ == "__main__":
    assert __debug__
    check_crt()
    check_lattices()
    check_lists()
    check_marks()
