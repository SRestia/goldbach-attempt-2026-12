"""Run with D:/anaconda/python.exe -B check.py. No files are written."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
from math import comb
from fractions import Fraction
import numpy as np

K = 96
CASES = list(range(10_000, 20_001, 2)) + [100_000, 1_000_000, 2*7**7, 3_999_996, 4_000_000]
N = max(CASES)
omega = np.zeros(N+1, dtype=np.int16)
for p in range(2, N+1):
    if omega[p] == 0:
        u = p
        while u <= N:
            omega[u::u] += 1
            u *= p
wheel = np.gcd(np.arange(30), 30) == 1
residues = {r: [i for i in range(30) if wheel[i] and wheel[(r-i) % 30]]
            for r in range(0, 30, 2)}
binom = [[comb(k, i) for i in range(min(24, k)+1)] for k in range(K+1)]


def certificate(hist):
    # m_i = B F^(i)(0),  a = P/B, 2b = Q/B^2.
    h = list(map(int, hist))
    d = len(h)-1
    assert 2 <= d <= 24 and min(h) >= 0
    m = []
    for i in range(d+1):
        m.append(sum(h))
        h = [j*v for j, v in enumerate(h)][1:]
    B, P = m[:2]
    Q = m[2]*B-P*P
    powers = [v*B**i for i,v in enumerate(m)]
    # e[k] = k! B^k [t^k] exp(-a t-b t^2).
    e = [1]
    num, den = 0, B
    for k in range(1, K+1):
        e.append(-P*e[-1] - ((k-1)*Q*e[-2] if k > 1 else 0))
        v = sum(c*w*e[k-i] for i,(c,w) in enumerate(zip(binom[k],powers)))
        if k <= 2:
            assert v == 0
        scale = B * max(k-1, 1)
        den *= scale
        num = num*scale**2 + v*v
    # On |t|=2, |G'| <= (d+a+4|b|) 3^(d+ceil(2a+4|b|)).
    c = (2*P*B+2*abs(Q)+B*B-1)//(B*B)
    M = (d+c)*3**(d+c)
    # Bounds in units of 10^-12, rounded outward.
    unit = 10**12
    lo = num*unit//den**2
    hi = lo + 1 + ((M*M*unit + 4**K-1)//4**K)
    assert hi-lo <= 2
    return lo, hi


def histograms(n):
    x = np.concatenate([np.arange(30+i if i < 7 else i,n-6,30)
                        for i in residues[n % 30]])
    a, b = omega[x], omega[n-x]
    j = a+b-2
    h = np.bincount(j)
    assert h.sum() == len(x) and h[0] == np.sum((a == 1) & (b == 1))
    v0, v2 = h.copy(), h.copy()
    v0[0] = 0
    v2[0] *= 2
    s = np.bincount(j[(a == 1) ^ (b == 1)], minlength=len(h))
    star = h + s * (-1)**np.arange(len(h))
    assert star[0] == h[0]
    return h, v0, v2, star


if __name__ == "__main__":
    stats = [[] for _ in range(4)]
    for n in CASES:
        hs = histograms(n)
        bounds = [certificate(h) for h in hs]
        for col, pair in zip(stats, bounds):
            col.append((*pair, n))
        if n >= 100_000:
            print(n, hs[0].tolist(), bounds)
    print(len(CASES), "cases. All bounds scaled by 10^12.")
    for name, col in zip(("true", "V0", "V2", "star"), stats):
        print(name, "min", min(col), "max", max(col),
              "pass", sum(u <= 10**12 for l,u,n in col),
              "fail", sum(l > 10**12 for l,u,n in col))
