"""直接核算 r2_mobius.md 的单行相关、归一化矩及卷积恒等式。

默认复现文中表格。--mode growing 排除固定乘数，--mode tenth
另取 Y=floor(X^(1/10)) 并调整 D。全程内存计算，只使用标准库。
"""

from argparse import ArgumentParser
from bisect import bisect_right
from math import exp, fsum, log, sqrt


def parameters(x, mode):
    root_log = sqrt(log(x))
    d_real = sqrt(x) * exp(-root_log / 2)
    if mode == "growing":
        y = int(exp(root_log / 4))
    elif mode == "tenth":
        y = int(x**0.1)
        while (y + 1) ** 10 <= x:
            y += 1
        while y**10 > x:
            y -= 1
        d_real /= y
    else:
        y = 1
    d = int(d_real)
    if d < 1:
        raise ValueError("D 太小，请提高 X")
    return y, d, x // d


def sieve(x):
    mu = [1] * (x + 1)
    lam = [0.0] * (x + 1)
    unseen = [True] * (x + 1)
    for p in range(2, x + 1):
        if not unseen[p]:
            continue
        for t in range(p, x + 1, p):
            mu[t] = -mu[t]
            unseen[t] = False
        for t in range(p * p, x + 1, p * p):
            mu[t] = 0
        t = p
        while t <= x:
            lam[t] = log(p)
            t *= p
    powers = [
        [t for t in range(2, x + 1) if t % 2 == parity and lam[t]]
        for parity in range(2)
    ]
    return mu, lam, powers


def stats(values, centers, x):
    mean = fsum(values[n] for n in centers) / len(centers)
    if mean == 0:
        return 0.0, 0.0, 0.0
    third = fsum((values[n] / mean) ** 3 for n in centers) / len(centers)
    return mean / x**1.5, max(values) / mean, third


def measure(x, mode):
    y, d_limit, u = parameters(x, mode)
    mu, lam, powers = sieve(x)
    centers = range(x // 2 + 2, x + 1, 2)
    weights = [0.0] + [log(m) for m in range(1, x + 1)]
    for e in range(2, y + 1):
        if lam[e]:
            for m in range(e, x + 1, e):
                weights[m] -= lam[e]
    for m in range(1, y + 1):
        weights[m] = 0.0

    # 先计算小 d 卷积与真实 Λ_{>Y} 之差，再按补数端素数幂平移。
    small = [0.0] * (x + 1)
    for d in range(1, d_limit + 1):
        if mu[d]:
            for t in range(d, x + 1, d):
                small[t] += mu[d] * weights[t // d]
    error = [0.0] * (x + 1)
    for t in range(1, x + 1):
        c = small[t] - (lam[t] if t > y else 0.0)
        if not c:
            continue
        ps = powers[t % 2]
        for p in ps[bisect_right(ps, x // 2 - t) : bisect_right(ps, x - t)]:
            error[t + p] += c * lam[p]

    # 同一个 m 的整行求和完毕，才对每个 N 取平方或负部平方。
    full = [0.0] * (x + 1)
    negative = [0.0] * (x + 1)
    for m in range(y + 1, u + 1):
        row = [0.0] * (x + 1)
        for k in range(d_limit + 1, x // m + 1):
            c = mu[k]
            if not c:
                continue
            t = m * k
            ps = powers[t % 2]
            for p in ps[bisect_right(ps, x // 2 - t) : bisect_right(ps, x - t)]:
                row[t + p] += c * lam[p]
        for n in centers:
            v = row[n]
            error[n] += weights[m] * v
            full[n] += m * v * v
            if v < 0:
                negative[n] += m * v * v

    max_error = max(abs(error[n]) for n in centers)
    if max_error > 1e-6:
        raise ArithmeticError(f"卷积核对误差过大 {max_error:g}")
    mean, peak, third = stats(full, centers, x)
    _, neg_peak, neg_third = stats(negative, centers, x)
    # 对截除小乘数的版本也沿用文中统一的 J_X 上界。
    j_x = fsum(log(m) ** 2 / m for m in range(2, u + 1))
    tail = fsum((j_x * negative[n] / n**2) ** 3 for n in centers)
    print(
        f"{x} {y} {d_limit} {u} {mean:.5f} {third:.5f} {neg_third:.5f} "
        f"{neg_third / x**0.25:.5f} {tail:.0f} {max_error:.5g} "
        f"{peak:.5f} {neg_peak:.5f}",
        flush=True,
    )


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--powers", nargs="+", type=int, default=list(range(8, 16)))
    parser.add_argument("--mode", choices=["base", "growing", "tenth"], default="base")
    args = parser.parse_args()
    if min(args.powers) < 8:
        parser.error("请选取至少为 8 的幂次")
    print("X Y D U mean/X^1.5 K3 K3neg K3neg/X^.25 T error peak/mean neg_peak/mean")
    for j in args.powers:
        measure(1 << j, args.mode)


if __name__ == "__main__":
    main()
