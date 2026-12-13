"""WB7_02 数值复核。以 -B 运行，只向标准输出写数据。"""
import os
import sys
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

from math import exp, gcd, isqrt, log, sqrt
import numpy as np


def arithmetic(x):
    """返回 Liouville 函数、素数指示、Mangoldt 函数、截断的小素因子种数和 Möbius 函数。"""
    prime = np.ones(x + 1, dtype=bool)
    prime[:2] = False
    for p in range(2, isqrt(x) + 1):
        if prime[p]:
            prime[p * p::p] = False
    lam = np.ones(x + 1, dtype=np.int8)
    lam[0] = 0
    mu = np.ones(x + 1, dtype=np.int8)
    mu[0] = 0
    mang = np.zeros(x + 1)
    omega = np.zeros(x + 1, dtype=np.int16)
    z = int(32 * sqrt(log(x)))
    for p in map(int, np.flatnonzero(prime)):
        if p <= z:
            omega[p::p] += 1
        mu[p::p] *= -1
        mu[p*p::p*p] = 0
        a = p
        while a <= x:
            lam[a::a] *= -1
            mang[a] = log(p)
            a *= p
    return lam, prime, mang, omega, mu


def span(v):
    s = v.cumsum()
    if not s.size:
        return 0
    return max(0, s.max().item()) - min(0, s.min().item())


def mixed(n, y, delta):
    """按 g=(d,e), d=gi, e=gj, (i,j)=1 枚举。delta[m] 定义在 1..n-1。"""
    total = full = entries = 0
    v = delta.tolist()
    for g in range(1, y + 1):
        if n % g:
            continue
        z = n // g
        for i in range(1, y // g + 1):
            d = g * i
            for j in range(1, y // d + 1):
                if gcd(i, j) != 1:
                    continue
                h = d * j
                first = d * ((z * pow(i, -1, j)) % j or j)
                entries += (n - 1 - first) // h + 1
                s = lo = hi = 0
                for m in range(first, n, h):
                    s += v[m]
                    if s < lo:
                        lo = s
                    if s > hi:
                        hi = s
                total += hi - lo
                full += abs(s)
    return total, full, entries


def direct(n, y, delta):
    data = []
    for d in range(1, y + 1):
        for e in range(1, y + 1):
            if d * e > gcd(d, e) * y:
                continue
            a = np.array([delta[m] for m in range(1, n)
                          if m % d == 0 and (n - m) % e == 0])
            data.append((span(a), abs(int(a.sum())), a.size))
    return tuple(map(sum, zip(*data)))


def residual(delta, mang):
    """计算 delta(r) log r - (Lambda * delta)(r)。下标 0 留空。"""
    n = len(delta)
    res = np.zeros(n)
    res[1:] = np.log(np.arange(1, n)) * delta[1:]
    for a in map(int, np.flatnonzero(mang[:n])):
        res[a::a] -= mang[a] * delta[1:(n - 1) // a + 1]
    return res


def inverse_residual(delta, mu):
    """计算 mu * (delta log)。"""
    n = len(delta)
    f = np.zeros(n)
    f[1:] = delta[1:] * np.log(np.arange(1, n))
    res = np.zeros(n)
    for a in map(int, np.flatnonzero(mu[:n])):
        res[a::a] += float(mu[a]) * f[1:(n - 1) // a + 1]
    return res


def verify_small():
    lam, _, mang, _, mu = arithmetic(96)
    one = np.ones(97)
    one[0] = 0
    assert np.max(np.abs(residual(one, mang))) < 1.e-12
    assert np.max(np.abs(inverse_residual(one, mu) - mang)) < 1.e-12
    for n in range(4, 97):
        v = np.zeros(n, dtype=np.int8)
        v[1:] = lam[1:n] * lam[n - 1:0:-1]
        inv = inverse_residual(v, mu)
        for r in range(1, n):
            assert abs(sum(inv[d] for d in range(1, r + 1) if not r % d)
                       - log(r) * v[r]) < 1.e-12
        for y in {1, isqrt(n), isqrt(isqrt(n ** 3)), n}:
            assert direct(n, y, v) == mixed(n, y, v)
        assert sum(abs(int(v[e])) for e in range(n // 2 + 1, n)) == (n - 1) // 2


def trial(n):
    y = isqrt(isqrt(n ** 3))
    lam, prime, mang, omega, mu = arithmetic(n)
    pp = prime[1:n] & prime[n-1:0:-1]
    v = np.zeros(n, dtype=np.int8)
    v[1:] = lam[1:n] * lam[n-1:0:-1]
    assert not (1 - v[1:])[pp].any()
    b, full, entries = mixed(n, y, v)
    ptest = v[1:] * prime[n-1:0:-1]
    u = sum(span(ptest[e-1::e]) for e in range(1, y + 1))
    h = n * exp(-sqrt(log(n)))
    ok = (omega[:n] >= 2) & (np.arange(n) >= h)
    delta = v.copy()
    delta[1:] *= ok[1:] & ok[n-1:0:-1]
    assert not delta[1:][(mang[1:n] + mang[n-1:0:-1]) > 0].any()
    m = np.count_nonzero(delta)
    s = int(v.sum())
    assert int(((1 + delta) * v).sum()) == s + m
    assert int(((1 - delta) * v).sum()) == s - m
    r = residual(delta, mang)
    weak = sum(span(r[e::e]) for e in range(1, y + 1))
    kv = inverse_residual(v, mu)
    assert np.max(abs(kv[1:][prime[1:n]] - (v[1:]*mang[1:n])[prime[1:n]])) < 1.e-12
    c = sum(span(kv[e::e]) for e in range(1, y + 1))
    kd = inverse_residual(delta, mu)
    assert not kd[mang[:n] > 0].any()
    cd = sum(span(kd[e::e]) for e in range(1, y + 1))
    norm = n * log(n)
    print(n, y, np.count_nonzero(pp), s, b, full, entries, u, m,
          f"{abs(r).sum()/norm:.6f}", f"{weak/norm:.6f}",
          f"{c/n:.6f}", f"{cd/n:.6f}", flush=True)


def block(x):
    """整个 (X/2,X] 的偶数，不抽样。除以偶数个数得到样本的均方根。"""
    lam, _, _, _, mu = arithmetic(x)
    y = isqrt(isqrt(x ** 3))
    b2 = c2 = cnt = 0
    for n in range(x // 2 + 2, x + 1, 2):
        v = np.zeros(n, dtype=np.int8)
        v[1:] = lam[1:n] * lam[n-1:0:-1]
        b, _, _ = mixed(n, y, v)
        kv = inverse_residual(v, mu)
        c = sum(span(kv[e::e]) for e in range(1, y + 1))
        b2 += b * b
        c2 += c * c
        cnt += 1
    print(x, y, cnt, f"{sqrt(b2/cnt)/x:.6f}", f"{sqrt(c2/cnt)/x:.6f}", flush=True)


if __name__ == "__main__":
    verify_small()
    print("cross-check 4..96 OK")
    if "--blocks" in sys.argv:
        print("X Y count rms(B)/X rms(C)/X")
        for k in range(8, 13):
            block(2 ** k)
    else:
        print("N Y PP L B Bfull entries U M L1_R/(NlogN) weak_R/(NlogN) C/N C_mask/N")
        for k in (10, 12, 14, 16, 18, 20):
            trial(2 ** k)
