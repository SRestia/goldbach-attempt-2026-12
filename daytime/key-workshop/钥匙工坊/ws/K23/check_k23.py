"""K23 八点预筛。只计算真素数与随机反射子集，不读取快照。"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import math
import numpy as np


def primes_to(n):
    ok = np.ones(n + 1, bool)
    ok[:2] = False
    for p in range(2, math.isqrt(n) + 1):
        if ok[p]:
            ok[p*p::p] = False
    return np.flatnonzero(ok)


def series(t, primes, base):
    result = np.full(t.shape, base)
    b = t.copy()
    for r in primes[primes <= math.isqrt(int(t.max()))]:
        z = b % r == 0
        if r > 2:
            result[z] *= (r - 1) / (r - 2)
        while z.any():
            b[z] //= r
            z = b % r == 0
    z = b > 1
    result[z] *= (b[z] - 1) / (b[z] - 2)
    return result


def test(n, support, scale, t, main):
    w = np.zeros(2*n)
    w[support] = scale * np.log(support)
    # 支撑止于 n-1，零填充至 2n 后无循环混叠。
    corr = np.fft.irfft(np.fft.rfft(w)**2)
    x = corr[t] / t - main
    cost = np.zeros(len(t))
    while x.shape[1] > 1:
        left, right = x[:, ::2], x[:, 1::2]
        cost += np.linalg.norm((left - right)/2, axis=1)
        x = (left + right)/2
    return float(cost.max()), int(cost.argmax() + 1)


if __name__ == "__main__":
    primes = primes_to(2**22)
    base = 2 * np.prod(1. - 1. / (primes[1:] - 1.)**2)
    print("numpy", np.__version__, "2C2", base)
    print("k D max_prime d_prime max_control d_control")
    for k in (16, 18, 20, 22):
        n = 2**k
        D = int(n**.25 * math.log(n)**2)
        t = n - 2 * np.arange(1, D+1)[:, None] * np.arange(8)[None, :]
        assert t.min() > 0
        main = series(t, primes, base)
        P = primes[primes < n]
        u = np.random.default_rng(n).integers(0, 2, n//2+1)
        V = P[(P != n//2) & (u[np.minimum(P, n-P)] == (P < n//2))]
        assert not np.intersect1d(V, n - V).size
        print(k, D, *test(n, P, 1, t, main), *test(n, V, 2, t, main))
