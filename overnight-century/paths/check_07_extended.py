"""有限样本复核 07D、07F 和 07G 的精确等式。"""

from fractions import Fraction as F
from itertools import product
from math import gcd


def check_split():
    count = 0
    for a, b in ((7, 11), (11, 13), (13, 17)):
        D = 19
        for m, ell, r, s in product(range(1, 13), repeat=4):
            c, d = gcd(m, s), gcd(r, ell)
            if c > 6 or d > 6:
                continue
            nu = c * d
            P, Q = (D * b * m // c, s // c), (D * a * r // d, ell // d)
            assert (gcd(*P) == 1) == (gcd(D * b, s // c) == 1)
            assert (gcd(*Q) == 1) == (gcd(D * a, ell // d) == 1)
            det = P[0] * Q[1] - Q[0] * P[1]
            t = b * m * ell - a * r * s
            assert nu * det == D * t
            assert t % nu == 0
            for N in (8, 12, 20, 25, 32):
                if gcd(N, ell * s) > 1:
                    continue
                assert (det % (N * D) == 0) == (t % N == 0)
                if t == N * (b - a):
                    assert (b - a) % nu == 0
                count += 1
    print(f"D7 scaled determinant cases {count}")


def check_local():
    count = 0
    for p in (2, 3, 5, 7, 11, 13):
        all_classes = [0] * p
        unit_classes = [0] * p
        v0_classes = [0] * p
        for u, v, s, ell in product(range(p), repeat=4):
            if u == v == 0:
                continue
            H = (u * ell - v * s) % p
            all_classes[H] += 1
            unit_classes[H] += all((u, v, s, ell))
            v0_classes[H] += v == 0
        for H in range(p):
            nu = 1 if H == 0 else 2
            assert all_classes[H] == p * (p*p - 1)
            assert F(v0_classes[H], all_classes[H]) == F(1, p + 1)
            density = F(unit_classes[H], all_classes[H])
            assert density * (1 - F(1, p*p)) == (1 - F(1, p))**2 * (1 - F(nu, p))
            count += 1
    print(f"F3 local density cases {count}")


def check_root():
    count = 0
    for N in (6, 10, 12, 16, 25, 30, 36, 60, 144):
        for a, b in ((1, 2), (2, 3), (3, 5), (5, 7), (7, 11)):
            if gcd(a * b, N) > 1:
                continue
            for h in range(1, (N - 1) // b + 1):
                n, n2 = N - a * h, N - b * h
                for m, r in product(range(1, n + 1), range(1, n2 + 1)):
                    if n % m or n2 % r:
                        continue
                    ell, s = n // m, n2 // r
                    u, v, H = b * m, a * r, N * (b - a)
                    assert u * ell - v * s == H
                    if gcd(u, v) > 1:
                        assert H % gcd(u, v) == 0
                        continue
                    x = F((-H * pow(v, -1, u)) % u, u)
                    y = s // u + x
                    assert s == u * y and ell == v * y + F(H, u)
                    assert h == F(N, b) - m * r * y
                    count += 1
    print(f"F5/F6 continuous parameter inversions {count}")


def smooth(n, primes):
    q = n
    for p in primes:
        while q % p == 0:
            q //= p
    return n // q


def check_crt():
    count = 0
    for z, N, a, b in product(((2,), (2, 3)), (5, 6, 8, 10, 12, 18, 24),
                              (5, 7, 11), (5, 7, 11)):
        if gcd(a, b) > 1 or gcd(a*b, N) > 1:
            continue
        H = N * (b - a)
        for d, e in product(range(1, 24), repeat=2):
            dz, ez = smooth(d, z), smooth(e, z)
            s, g = gcd(dz, ez), gcd(d, e)
            r = g // s
            A, B = gcd(a, d) == 1, gcd(b, e) == 1
            theory = F(s * (H % s == 0), d*e) * (
                A * B * r * (H % r == 0) - A - B + 1)
            # 整个最小公倍数周期上，用乘 d,e 后的整数权直接求和。
            total = 0
            mod = d * e // g
            for h in range(mod):
                n, n2 = N - a*h, N - b*h
                wd = d * (n % d == 0) - dz * (n % dz == 0)
                we = e * (n2 % e == 0) - ez * (n2 % ez == 0)
                total += wd * we
            assert theory == F(total, mod * d * e)
            count += 1
    print(f"G7 exact CRT coefficients {count}")


def check_vaughan():
    def mu(n):
        ans = 1
        for p in range(2, n + 1):
            if n % p == 0:
                ans *= -1
                n //= p
                if n % p == 0:
                    return 0
        return ans

    def divisors(n):
        return [d for d in range(1, n + 1) if n % d == 0]

    count = 0
    for n, U, V in product(range(1, 101), (2, 3, 9), (2, 4, 5)):
        for p in (2, 3, 5, 7, 11, 13):
            # 逐 log p 系数验算，无浮点误差。
            def log_p(n):
                k = 0
                while n % p == 0:
                    n //= p
                    k += 1
                return k

            def lam(n):
                return int(n > 1 and p ** log_p(n) == n)

            ds = divisors(n)
            short = sum(mu(r) * log_p(n // r) for r in ds if r <= U)
            short -= sum(mu(r) * lam(u) for r in ds for u in ds
                         if r <= U and u <= V and n % (r*u) == 0)
            long = sum(mu(r) * lam(u) for r in ds for u in ds
                       if r > U and u > V and n % (r*u) == 0)
            assert short + long + lam(n) * (n <= V) == lam(n)
            count += 1
    print(f"G3 Vaughan coefficient cases {count}")


if __name__ == "__main__":
    assert __debug__
    check_split()
    check_local()
    check_root()
    check_crt()
    check_vaughan()
