"""Exploratory floating test only. Requires NumPy. No files or network."""
import math
import numpy as np


def sieve(x):
    p = np.ones(x+1, dtype=bool)
    p[:2] = False
    for k in range(2, math.isqrt(x)+1):
        if p[k]:
            p[k*k::k] = False
    return p


def bump(indices, center, scale):
    # Exact integer numerators keep the flat parts and endpoints unambiguous.
    u = (3*scale - np.abs(1000*indices-center*scale))/scale
    w = np.zeros(u.size)
    w[u >= 1] = 1
    active = (u > 0) & (u < 1)
    t = u[active]
    w[active] = 1/(1+np.exp(np.clip(1/t-1/(1-t), -700, 700)))
    return w


def pair_count(a, b, start, n):
    size = 1 << (a.size+b.size-2).bit_length()
    conv = np.fft.irfft(np.fft.rfft(a, size)*np.fft.rfft(b, size), size)
    assert (n >= start).all() and (n < start+a.size+b.size-1).all()
    return 2*conv[n-start]  # two orderings, same-peak sums cannot occur here


def series(n, primes):
    # Rounded C2, used only in this pilot. Factor even n by trial division in parallel.
    result = np.full(n.size, 2*0.6601618158468696)
    rest = n.copy()
    for p in np.flatnonzero(primes[:math.isqrt(int(n[-1]))+1]):
        mask = rest % p == 0
        if p > 2:
            result[mask] *= (p-1)/(p-2)
        while np.any(mask):
            rest[mask] //= p
            mask = rest % p == 0
    mask = rest > 2
    result[mask] *= (rest[mask]-1)/(rest[mask]-2)
    return result


def experiment(power):
    x = 2**power
    n = np.arange(2*((949*x+1999)//2000), 951*x//1000+1, 2, dtype=np.int64)
    target = np.argmin(np.abs(100*n-95*x))
    n0 = n[target]
    p = sieve(x)
    s = series(n, p)
    d = []
    shadow = []
    rng = np.random.default_rng(20261212)
    # Random independent choices on the reflection orbits below n0.
    u = np.zeros(x+1, dtype=bool)
    lo = np.arange(1, n0//2)
    hi = n0-lo
    bit = rng.integers(0, 2, size=lo.size, dtype=np.int8).astype(bool)
    u[lo] = p[lo] & bit
    u[hi] = p[hi] & ~bit
    assert not np.any(u[:n0+1] & u[n0::-1])
    for c in (20, 40, 60):
        parts = []
        for a in (c, 950-c):
            m = np.arange((a-3)*x//1000, (a+3)*x//1000+1, dtype=np.int64)
            v = bump(m, a, x)
            parts.append((m, v, v*p[m]*np.log(m), 2*v*u[m]*np.log(m)))
        l, h = parts
        totals = [pair_count(l[i], h[i], l[0][0]+h[0][0], n) for i in (1, 2, 3)]
        mass = .99*s*totals[0]
        assert mass.min() > 0 and abs(totals[2][target]) < 1e-7
        d.append(np.maximum(1-totals[1]/mass, 0)**2)
        shadow.append(np.maximum(1-totals[2]/mass, 0)**2)
    assert abs(math.prod(y[target] for y in shadow)-1) < 1e-9
    return (power, n.size, n0, *(v.sum() for v in d), (d[0]*d[1]).sum(),
            np.prod(d, axis=0).sum(), np.prod(shadow, axis=0).sum())


if __name__ == "__main__":
    print("log2X   count   N0    S1    S2    S3    S12    S123    S123_shadow")
    for k in range(16, 23):
        print(" ".join(f"{v:.8g}" for v in experiment(k)))
