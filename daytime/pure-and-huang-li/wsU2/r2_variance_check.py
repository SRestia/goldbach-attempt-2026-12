"""Numerical checks for the unconditional identities in r2_variance.md.

Run with D:/anaconda/python.exe -B -I r2_variance_check.py
Uses NumPy FFTs, checks three entries of each block by direct sums.
All floating-point values are numerical observations, not certificates.
"""
from math import log, isqrt
import numpy as np


def root_floor(x, d):
    y = round(x**(1/d))
    while y**d > x:
        y -= 1
    while (y+1)**d <= x:
        y += 1
    return y


def functions(x):
    mu = np.ones(x+1, dtype=np.int32)
    phi = np.arange(x+1, dtype=np.int32)
    lam = np.zeros(x+1)
    mu[0] = 0
    for p in range(2, x+1):
        if phi[p] == p:
            phi[p::p] -= phi[p::p]//p
            mu[p::p] *= -1
            if p <= isqrt(x):
                mu[p*p::p*p] = 0
            q = p
            while q <= x:
                lam[q] = log(p)
                q *= p
    return mu, phi, lam


def convolution(x, f, g):
    return np.fft.irfft(np.fft.rfft(f, 2*x)*np.fft.rfft(g, 2*x), 2*x)


def test(x):
    y, q = root_floor(x, 3), root_floor(x**4, 9)
    u = x//y
    mu, phi, lam = functions(x)
    major = np.zeros(x+1)
    for d in range(1, q+1):
        major[d::d] += d*sum(mu[d*r]*mu[r]/phi[d*r] for r in range(1, q//d+1))
    residual = lam-major
    a1 = np.log(np.maximum(np.arange(x+1), 1))
    for d in range(2, y+1):
        a1[d::d] -= lam[d]
    assert max(abs(a1[:y+1])) < 1e-12
    a1[:y+1] = 0.0
    true_tail = lam.copy()
    true_tail[:y+1] = 0.0
    recovered = np.zeros(x+1)
    for k in range(1, u+1):
        if mu[k]:
            recovered[k::k] += mu[k]*a1[1:x//k+1]
    assert max(abs(recovered-true_tail)) < 1e-11
    centers = np.arange(x//2+2, x+1, 2)
    total = np.zeros(centers.size)
    ft = np.fft.rfft(residual, 2*x)
    # All desired indices are positive and <=x, so wrap-around at 2x
    # only changes the unused index 0.
    for k in range(y+1, u+1):
        z = np.zeros((2, x+1))
        z[0, 2*k::k] = 1
        z[1, 2*k::k] = a1[2:x//k+1]
        e = np.fft.irfft(np.fft.rfft(z, 2*x)*ft, 2*x)[:, centers]
        total += k*(e[0]**2+e[1]**2)
    peak = np.argmax(total)
    for i in (0, peak, centers.size-1):
        n = int(centers[i])
        direct = 0.0
        for k in range(y+1, u+1):
            m = np.arange(2, (n-1)//k+1)
            seq = residual[n-k*m]
            direct += k*(seq.sum()**2+np.dot(seq, a1[m])**2)
        assert abs(direct-total[i]) < 1e-10*(1+abs(direct))

    # Deleting the high endpoint of each true pair leaves the fixed-center
    # sample untouched, but violates the untwisted identity on those primes.
    n = int(centers[peak])
    p = np.arange((n+1)//2, n-1)
    prime = phi == np.arange(x+1)-1
    p = p[prime[p] & prime[n-p]]
    assert len(p) and np.all(p > y)
    delta = np.zeros(x+1)
    delta[p] = lam[p]
    for k in range(y+1, u+1):
        if n > 2*k:
            assert not np.any(delta[n-2*k:0:-k])
    assert max(abs(recovered-(true_tail-delta))) >= log(n/2) - 1e-12
    both = convolution(x, true_tail, lam)[centers]
    separate = (convolution(x, true_tail, major)+convolution(x, recovered, residual))[centers]
    assert max(abs(both-separate)) < 1e-9*x
    norm = total/total.mean()
    print(f"{x:6} {y:3} {q:4} {n:6} {norm.max():.6f} "
          f"{np.mean(norm**4):.6f} {total.sum()/x**(8/3):.6f} "
          f"{np.sum((total/x**2)**4):.6e} {len(p):5}")


if __name__ == '__main__':
    print("X Y Q peak_N max/mean M4 sumV/X^(8/3) sumV4/X^8 deleted")
    for b in range(9, 17):
        test(2**b)
