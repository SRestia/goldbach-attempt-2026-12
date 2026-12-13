"""逐项核对 r2_power.md 的整数分解。仅使用标准库，不写文件。

D:/anaconda/python.exe -B -I r2_power_check.py
D:/anaconda/python.exe -B -I r2_power_check.py --include-27
D:/anaconda/python.exe -B -I r2_power_check.py --simplified
"""

import argparse
from array import array
from math import isqrt


def floor_power(x, a, b):
    """精确计算 floor(x ** (a/b))，本程序只用 0<a<b。"""
    left, right = 0, x + 1
    target = x**a
    while left + 1 < right:
        mid = (left + right) // 2
        if mid**b <= target:
            left = mid
        else:
            right = mid
    return left


def arithmetic_table(y, infinity):
    least = [infinity] * (y + 1)
    greatest = [1] * (y + 1)
    mu = [1] * (y + 1)
    primes = []
    for p in range(2, y + 1):
        if greatest[p] != 1:
            continue
        primes.append(p)
        for n in range(p, y + 1, p):
            least[n] = min(least[n], p)
            greatest[n] = p
            mu[n] = -mu[n]
        for n in range(p * p, y + 1, p * p):
            mu[n] = 0
    return least, greatest, mu, primes


def check_scale(exponent, simplified):
    x = 1 << exponent
    y = floor_power(x, 2, 5) if simplified else floor_power(x, 7, 20)
    u_limit = x // y
    w = floor_power(x, 1, 15)
    z = floor_power(x, 4, 15)
    z1 = floor_power(x, 1, 5)
    least, greatest, mu, primes = arithmetic_table(y, x + 1)
    big = [p for p in primes if p > z1]
    prefix = [d for d in range(w + 1, z + 1) if d // greatest[d] <= w]
    other = [k for k in range(z + 1, y + 1)
             if greatest[k] > z1 and k // greatest[k] <= w]
    counts = [0] * 8
    max_size = 0
    for q in primes:
        if q * y <= u_limit:
            continue
        # 固定 q 后仅下标 km 可能碰撞，不必保留整个 (kqm,q) 字典。
        limit = x // q
        diff = array("i", [0]) * (limit + 1)
        max_size = max(max_size, len(diff) * diff.itemsize)

        # 原式系数为 -mu(k)。用重组系数减原式系数。
        for k in range(u_limit // q + 1, y + 1):
            if mu[k]:
                last = limit // k
                counts[0] += last
                for n in range(k, k * last + 1, k):
                    diff[n] += mu[k]

        # 在给定 q 下从内外指标还原新权的贡献。
        for a in range(y // q + 1, min(y, u_limit // q) + 1):
            t = a * q
            if not mu[a]:
                continue
            if simplified:
                choices = range(2, y // a + 1)
            else:
                choices = prefix
            for d in choices:
                if d * a > y:
                    break
                if not mu[d] or greatest[d] >= least[a]:
                    continue
                if simplified:
                    if greatest[d] * t <= u_limit:
                        continue
                elif d * t <= u_limit:
                    continue
                k = a * d
                assert k * q > u_limit
                coeff = -mu[a] * mu[d]
                last = limit // k
                counts[1] += last
                for n in range(k, k * last + 1, k):
                    diff[n] += coeff

        if simplified:
            remaining = [k for k in range(2, y + 1)
                         if greatest[k] * q > u_limit]
        else:
            remaining = [k for k in other if k * q > u_limit]
        for k in remaining:
            if not mu[k]:
                continue
            small_limit = y // k if simplified else w
            for m in range(1, min(small_limit, limit // k) + 1):
                diff[k * m] -= mu[k]
                counts[6] += 1
            choices = range(small_limit + 1, min(y, u_limit // k) + 1) \
                if simplified else prefix
            for d in choices:
                t = k * d
                if not y < t <= u_limit:
                    continue
                if simplified and t > greatest[d] * y:
                    continue
                for r in range(1, limit // t + 1):
                    if greatest[d] <= least[r]:
                        diff[t * r] -= mu[k]
                        counts[2] += 1

        if not simplified:
            # 三种互斥的两大素数乘积回收方式。
            for p in big:
                if p * q > u_limit:
                    break
                for u in range(u_limit // (p * q) + 1, min(w, y // p) + 1):
                    if not mu[u]:
                        continue
                    for v in range(1, w + 1):
                        for r in big:
                            n = u * v * p * r
                            if n > limit:
                                break
                            if v * r > z:
                                diff[n] += mu[u]
                                counts[3] += 1
            for p in big:
                if p * q <= u_limit:
                    continue
                for r in big:
                    if p * r > u_limit or p * r > limit:
                        break
                    for u in range(1, min(w, y // p) + 1):
                        if not mu[u]:
                            continue
                        for v in range(z // r + 1, min(w, limit // (u * p * r)) + 1):
                            diff[u * v * p * r] += mu[u]
                            counts[4] += 1
            for r in big:
                if r * q > u_limit:
                    break
                for p in big:
                    if p * r > limit:
                        break
                    if min(p * r, p * q) <= u_limit:
                        continue
                    for u in range(1, min(w, y // p) + 1):
                        if not mu[u]:
                            continue
                        for v in range(z // r + 1, min(w, limit // (u * p * r)) + 1):
                            diff[u * v * p * r] += mu[u]
                            counts[5] += 1

        for p in primes:
            if p * q <= u_limit:
                continue
            for r in primes:
                if p * r > limit:
                    break
                if p * r > u_limit and (simplified or q * r > u_limit):
                    diff[p * r] += 1
                    counts[7] += 1

        for n, value in enumerate(diff):
            if value:
                raise AssertionError((exponent, simplified, q * n, q, value))
        del diff

    name = "Y=X^(2/5)" if simplified else "Y=X^(7/20)"
    print(f"{name}  X=2^{exponent}  Y={y}  U={u_limit}  "
          f"original={counts[0]}  groups={counts[1:]}  "
          f"mismatches=0  peak_counter_bytes={max_size}", flush=True)


def check_cancellation():
    x = 1 << 60
    y = floor_power(x, 7, 20)
    u_limit = x // y
    p, q, r = 750019, 750037, 750059
    assert all(all(n % j for j in range(2, isqrt(n) + 1)) for n in (p, q, r))
    assert min(p * q, p * r, q * r) > u_limit and 2 * p * q * r < x
    assert all(u * p <= y and v * r <= y for u, v in ((1, 2), (2, 1)))
    print(f"X=2^60  2pqr={2*p*q*r}  min_pair={min(p*q,p*r,q*r)}  "
          f"U={u_limit}  coefficients=(+1,-1)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--include-27", action="store_true",
                        help="Also enumerate the longer X=2^27 case.")
    parser.add_argument("--simplified", action="store_true",
                        help="Also verify the moving prefix version with Y=floor(X^(2/5)).")
    args = parser.parse_args()
    exponents = [16, 20, 24] + ([27] if args.include_27 else [])
    for exponent in exponents:
        check_scale(exponent, False)
        if args.simplified:
            check_scale(exponent, True)
    check_cancellation()


if __name__ == "__main__":
    main()
