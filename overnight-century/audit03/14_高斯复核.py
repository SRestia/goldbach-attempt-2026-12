"""数值复核 mellin/12 的导子、奇特征折叠与高斯相关；非证明证书。"""
from math import exp, gcd, log, pi, sqrt, sin
import mpmath as mp
import numpy as np
from scipy.integrate import quad_vec
from scipy.special import k0

mp.mp.dps = 35


def check_euler():
    largest = mp.mpf(0)
    cases = 0
    for d, primitive in [(3, [0, 1, -1]), (4, [0, 1, 0, -1]),
                         (5, [0, 1, 1j, -1j, -1])]:
        for factor in [2, 6]:
            modulus = d * factor
            chi = [primitive[j % d] if gcd(j, modulus) == 1 else 0
                   for j in range(modulus)]
            for t in [mp.mpf("0.37"), mp.mpf("-2.61")]:
                s = mp.mpf("0.5") + 1j * t
                val = -2 * mp.re(mp.dirichlet(s, chi, derivative=1) /
                                 mp.dirichlet(s, chi))
                target = mp.log(d / mp.pi) + mp.re(mp.digamma((s + 1) / 2))
                for p in [2, 3, 5]:
                    if modulus % p == 0 and d % p:
                        z = primitive[p % d] * mp.power(p, -s)
                        target -= 2 * mp.log(p) * mp.re(z / (1 - z))
                err = abs(val - target)
                assert err < mp.mpf("1e-26"), (d, modulus, t, err)
                largest = max(largest, err)
                cases += 1
    print("Euler/FE", cases, "max_abs", mp.nstr(largest, 5))


def check_gaussian():
    largest = 0.
    max_tail = 0.
    cases = 0
    for N in [6, 8, 12, 18, 20, 24, 30, 42, 60, 84, 120, 210]:
        labels = [m for m in range(1, N // 2) if gcd(m, N) == 1]
        index = {m: i for i, m in enumerate(labels)}
        ks = np.array([N - m for m in labels], dtype=float)
        lookup = np.array([[index[min((int(k) * m) % N, (-int(k) * m) % N)]
                            for m in labels] for k in ks])
        signs = np.array([[1 if (int(k) * m) % N < N // 2 else -1
                           for m in labels] for k in ks])
        vals = np.array(labels, dtype=float)[:, None] + N * np.arange(-32, 33)
        # 在整个积分区间两端均用原高斯周期和，绕开正弦表达式。
        def fun(logs):
            s = exp(logs)
            f = (vals * np.exp(-pi * (vals / s)**2)).sum(axis=1) * s**(-1.5)
            vf = vals[None, :, :]
            scales = (ks * s)[:, None, None]
            second = (vf * np.exp(-pi * (vf / scales)**2)).sum(axis=2)
            second *= (ks * s)[:, None]**(-1.5)
            return np.sum(signs * f[None, :] *
                          np.take_along_axis(second, lookup, axis=1), axis=1) / np.sqrt(ks)

        lhs, _ = quad_vec(fun, -4.0, log(12.), epsabs=4e-14, epsrel=3e-13)
        for k, x in zip(ks, lhs):
            z = k / N
            base = 2 * k / (N*N) * k0(2*pi*z) * sin(2*pi*z)
            rhs = 0.
            for ell in range(1, 31):
                count = sum(ell % j == 0 and gcd(j, N) == 1
                            for j in range(1, ell + 1))
                rhs += ell * count * k0(2*pi*ell*z) * sin(2*pi*ell*z)
            rhs *= 2 * k / (N*N)
            largest = max(largest, abs(rhs - x))
            max_tail = max(max_tail, abs(rhs / base - 1))
            assert abs(rhs - x) < 1e-12 and x < base/2 < 0, (N, k, x, rhs)
            cases += 1
    print("Gaussian", cases, "max_abs", "%.3g" % largest,
          "max_relative_tail", "%.6g" % max_tail)


if __name__ == "__main__":
    check_euler()
    check_gaussian()

