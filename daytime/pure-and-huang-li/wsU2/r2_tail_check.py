"""计算 r2_power.md 第 10 节的负尾三阶量和 (21) 的实际主项比。

示例
    D:/anaconda/python.exe -B -I r2_tail_check.py
    D:/anaconda/python.exe -B -I r2_tail_check.py --powers 12 13 14

标准库，内存计算。各中心直接求和，浮点结果不作为整数证书。
"""

import argparse
from math import exp, fsum, isqrt, log, log1p


def floor_power(x, a, b):
    left, right = 0, x + 1
    while left + 1 < right:
        mid = (left + right) // 2
        if mid**b <= x**a:
            left = mid
        else:
            right = mid
    return left


def prime_table(limit):
    prime = bytearray([1]) * (limit + 1)
    prime[:2] = bytes(2)
    for p in range(2, isqrt(limit) + 1):
        if prime[p]:
            prime[p * p::p] = bytes((limit - p * p) // p + 1)
    return prime


def data(x, y, u, q_limit, prime, twin):
    # big_s[n] 是有限截断奇异级数，N 内全部素因子已计。
    big_s = [twin] * (x + 1)
    lam = [0.0] * (x + 1)
    plog = [0.0] * (x + 1)
    mu = [1] * (u + 1)
    phi = list(range(u + 1))
    least = [x + 1] * (u + 1)
    greatest = [1] * (u + 1)
    a1 = [0.0] * (u + 1)
    divisors = [[] for _ in range(u + 1)]
    for d in range(1, u + 1):
        for n in range(d, u + 1, d):
            divisors[n].append(d)
    for p in range(2, x + 1):
        if not prime[p]:
            continue
        plog[p] = log(p)
        power = p
        while power <= x:
            lam[power] = plog[p]
            if power > y:
                for b in range(power, u + 1, power):
                    a1[b] += plog[p]
            power *= p
        if p > 2:
            multiplier = (p - 1) / (p - 2)
            for n in range(p, x + 1, p):
                big_s[n] *= multiplier
        for n in range(p, u + 1, p):
            phi[n] -= phi[n] // p
            mu[n] = -mu[n]
            least[n] = min(least[n], p)
            greatest[n] = p
        for n in range(p * p, u + 1, p * p):
            mu[n] = 0

    # 逐个 d 累加 B_Q 的 Ramanujan 除数展开。
    residual = lam.copy()
    for d in range(1, q_limit + 1):
        beta = d * fsum(mu[q] * mu[q // d] / phi[q]
                        for q in range(d, q_limit + 1, d))
        for n in range(d, x + 1, d):
            residual[n] -= beta
    return big_s, lam, plog, mu, least, greatest, a1, divisors, residual


def coefficients(x, y, u, q_limit, lam, plog, mu, least, greatest, a1, div):
    """按第 10.3 节四行公式直接生成 H_t(b)，先有符号合并再取负部。"""
    result = []
    for t in range(y + 1, u + 1):
        short = fsum(mu[t // e] * lam[e] for e in div[t]
                     if e <= y and t // e <= y) if t > q_limit else 0.0
        first = [(t // q, -mu[t // q] * plog[q]) for q in div[t]
                 if q <= y and plog[q] and mu[t // q]]
        second = [(greatest[k], greatest[t // k], -mu[k]) for k in div[t]
                  if 2 <= k <= y and t // k >= 2 and mu[k]
                  and greatest[k] * y > u and t <= y * greatest[t // k]]
        row = []
        for b in range(2, x // t + 1):
            terms = [mu[t] * a1[b], -short]
            for r, c in first:
                terms.append(c * sum(mu[d] for d in div[b]
                                     if d >= 2 and d * r <= y
                                     and greatest[d] * t > u
                                     and greatest[d] < least[r]))
            for p, largest, c in second:
                terms.append(c * fsum(plog[q] for q in div[b]
                                      if q <= y and plog[q] and p * q > u
                                      and least[b // q] >= largest))
            coeff = fsum(terms)
            if coeff:
                row.append((t * b, coeff))
        if row:
            result.append((t, row))
    return result


def check_merged(x, y, u, q_limit, rows, lam, plog, mu, a1, greatest):
    """独立从原分解核对每个补数上已合并的全部系数。"""
    difference = [0.0] * (x + 1)
    for _, row in rows:
        for n, coefficient in row:
            difference[n] += coefficient
    for k in range(y + 1, u + 1):
        for b in range(2, x // k + 1):
            difference[k * b] -= mu[k] * a1[b]
    for k in range(1, y + 1):
        for e in range(2, y + 1):
            ke = k * e
            if not mu[k] or not lam[e] or ke <= q_limit:
                continue
            if ke <= u:
                for n in range(2 * ke, x + 1, ke):
                    difference[n] += mu[k] * lam[e]
            elif plog[e]:
                for m in range(1, x // ke + 1):
                    # k 前缀成功，或 k 前缀失败而 m 前缀成功。
                    # 失败条件由最后一个（最大）素因子判定。
                    if greatest[k] * e <= u or (
                        k * m > y and
                        not (k * m > u and k * (m // greatest[m]) <= y)
                    ):
                        difference[ke * m] += mu[k] * lam[e]
    max_error = max(map(abs, difference))
    if max_error > 1e-9:
        raise ArithmeticError(("coefficient mismatch", max_error))
    return max_error


def block_plan(y, u, x, ratio):
    """从 Y 出发分组，边界只作整数比较，末段截到 U，空段跳过。"""
    edges = []
    j = 0
    while not edges or edges[-1] < u:
        j += 1
        if ratio == "2":
            bound = y * (1 << j)
        elif ratio == "sqrt2":
            bound = isqrt(y * y * (1 << j))
        elif ratio == "1.2":
            bound = y * 6**j // (5**j)
        elif ratio == "split":
            bound = isqrt(x) if j == 1 else u
        else:
            raise ValueError(ratio)
        if bound > (edges[-1] if edges else y):
            edges.append(min(bound, u))
    parts = []
    lo = y
    for hi in edges:
        w = fsum(1 / t for t in range(lo + 1, hi + 1))
        parts.append((lo, hi, w))
        lo = hi
    return parts


def measure(x, prime, twin, twin_cutoff):
    y = floor_power(x, 2, 5)
    u = x // y
    q_limit = floor_power(x, 4, 9)
    assert y < q_limit < u < y * y
    big_s, lam, plog, mu, least, greatest, a1, div, residual = data(
        x, y, u, q_limit, prime, twin)
    rows = coefficients(x, y, u, q_limit, lam, plog, mu, least, greatest, a1, div)
    err = check_merged(x, y, u, q_limit, rows, lam, plog, mu, a1, greatest)
    primes = [p for p in range(2, x) if plog[p]]
    base = 1.0 - log(2.0) * (1.0 - log(2.0))
    length_log = log(x)
    ds, margins, individual = [], [], []
    # 即使 H_t 整行为零，t 也应列入块的调和权。
    plans = {r: block_plan(y, u, x, r) for r in ("2", "sqrt2", "1.2", "split")}
    metrics = {r: [] for r in plans}

    for n in range(x // 2 + 2, x + 1, 2):
        tail_terms = []
        linear_terms = [0.0] * (u + 1)
        top, top_t = 0.0, 0
        for t, row in rows:
            s = 0.0
            for k, c in row:
                if k >= n:
                    break
                s += c * residual[n - k]
            linear_terms[t] = s
            excess = -s - n / (t * length_log)
            if excess > 0:
                weight = t * excess * excess
                if weight > top:
                    top, top_t = weight, t
                tail_terms.append(weight)
        d = length_log * fsum(tail_terms) / (n * n)
        individual.append((length_log * top / (n * n), top_t, n))
        for r, parts in plans.items():
            terms = []
            for lo, hi, w in parts:
                value = fsum(linear_terms[lo + 1:hi + 1])
                neg = max(-value - n * w / length_log, 0.0)
                terms.append((length_log * neg * neg / (n * n * w), lo + 1, hi))
            whole = fsum(z[0] for z in terms)
            largest, left, right = max(terms)
            metrics[r].append((whole, n, largest, left, right))
        if max(metrics[r][-1][0] for r in plans) > d + 1e-10:
            raise ArithmeticError(("block Jensen failure", x, n))
        if metrics["2"][-1][0] > metrics["sqrt2"][-1][0] + 1e-10:
            raise ArithmeticError(("nested block Jensen failure", x, n))
        goldbach = fsum(plog[p] * plog[n - p] for p in primes if p < n)
        ratio = (goldbach - fsum(linear_terms)) / (n * big_s[n])
        ds.append((d, n))
        margins.append((ratio, n))
    third = fsum(d**3 for d, _ in ds)
    maximum, peak = max(ds)
    minimum, trough = min(margins)
    # 有限乘积尾因子在 [1-1/twin_cutoff, 1]。
    guard = 1.0 - 1.0 / twin_cutoff
    certain = sum((ratio / guard if ratio >= 0 else ratio) < base
                  for ratio, _ in margins)
    possible = sum((ratio if ratio >= 0 else ratio / guard) < base
                   for ratio, _ in margins)
    print(f"raw {x} {y} {u} {q_limit} {len(ds)} {third:.10g} "
          f"{maximum:.10g} {peak} {sum(d > 1 for d, _ in ds)} "
          f"{minimum:.10g} {trough} {base-minimum:.10g} "
          f"{certain}..{possible} {err:.2g}", flush=True)
    peak_at = next(i for i, pair in enumerate(ds) if pair[1] == peak)
    largest, t, _ = individual[peak_at]
    rest = fsum((pair[0] - it[0])**3 for pair, it in zip(ds, individual))
    print(f"single {x} {t} {largest/maximum if maximum else 0:.8g} "
          f"{fsum(it[0]**3 for it in individual):.10g} {rest:.10g}", flush=True)
    for r, data_rows in metrics.items():
        total = fsum(m[0]**3 for m in data_rows)
        maximum, n, largest, left, right = max(data_rows)
        print(f"blocks {x} {r} {len(plans[r])} {total:.10g} {maximum:.10g} {n} "
              f"{largest/maximum if maximum else 0:.8g} {left}..{right}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--powers", type=int, nargs="+", default=list(range(8, 14)),
                        help="Check X=2^j for the specified integer exponents j >= 8.")
    args = parser.parse_args()
    if min(args.powers) < 8:
        parser.error("exponents must be at least 8")
    cap = max(1_000_000, 1 << max(args.powers))
    prime = prime_table(cap)
    twin = 2 * exp(fsum(log1p(-1.0 / (p - 1)**2)
                        for p in range(3, cap + 1, 2) if prime[p]))
    print("singular_product_cutoff", cap, "finite_twin_factor", twin)
    print("raw X Y U Q count Hminus max_d peak_N count_d_gt1 "
          "min_ratio trough_N max_deficit count_ratio_lt_base coeff_error")
    print("single X biggest_t_at_peak fraction_at_peak H_only_max_each_N H_drop_max_each_N")
    print("blocks X ratio blocks_count H max_d peak_N largest_block_fraction block_t_range")
    for exponent in args.powers:
        measure(1 << exponent, prime, twin, cap)


if __name__ == "__main__":
    main()
