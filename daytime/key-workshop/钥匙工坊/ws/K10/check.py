"""Finite diagnostic for the signed dyadic sums, with a reflection-free coloring."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from math import log, isqrt


def tables(n):
    prime = np.ones(n+1, dtype=bool)
    prime[:2] = False
    for p in range(2, isqrt(n)+1):
        if prime[p]:
            prime[p*p::p] = False
    ps = np.flatnonzero(prime)
    mu = np.ones(n+1, dtype=np.int8)
    mu[0] = 0
    for p in ps:
        mu[p::p] *= -1
        if p*p <= n:
            mu[p*p::p*p] = 0
    assert tuple(mu[1:13]) == (1,-1,-1,0,-1,1,-1,0,0,1,-1,0)
    return prime, ps, mu


def profile(x, h):
    t = 0.5-x
    s = t/h-1
    f = np.zeros_like(x)
    f[s >= 1] = t[s >= 1]
    inside = (s > 0) & (s < 1)
    u = s[inside]
    f[inside] = t[inside]/(1+np.exp(np.clip(1/u-1/(1-u), -700, 700)))
    return f


def test(n, h, prime, ps, mu):
    primes = ps[ps < n]
    sign = np.random.default_rng(n).choice(np.array([-1, 1], dtype=np.int8), n+1)
    left = primes[(2*primes < n) & prime[n-primes]]
    sign[n-left] = -sign[left]
    sign[n//2] = -1
    assert not np.any((sign[primes] == 1) & prime[n-primes] & (sign[n-primes] == 1))
    chi = np.ones(n+1, dtype=np.int8)
    for p in primes[sign[primes] == -1]:
        chi[p::p] *= -1  # only squarefree arguments used
    m = primes[(2*primes < n) & (mu[n-primes] != 0)]
    r = n-m
    src = np.log(m)
    ss = (src, src*(1+sign[m]), src)
    cc = (np.ones_like(m), 1+chi[r], 1+mu[r])
    twist = np.array([w*(1-(1-mu[r])*c) for w,c in zip(ss,cc)])
    lr = np.log(r)
    H = np.zeros(len(r))
    blocks = []
    for d in range(1, int(n**(0.5-h))+1):
        if not mu[d]:
            continue
        b = d.bit_length()-1
        while len(blocks) <= b:
            blocks.append(np.zeros(3))
        idx = np.flatnonzero(r % d == 0)
        f = mu[d]*profile(log(d)/lr[idx], h)
        H[idx] += f
        blocks[b] += (twist[:,idx]*f).sum(axis=1)
        # On this squarefree support the remaining Mobius sign is on the cofactor.
        assert np.array_equal(mu[d]*mu[r[idx]], mu[r[idx]//d])
    G = prime[r].astype(float)-(1-mu[r])*H
    # Independently sum the central profile over both divisors of each pair.
    direct = np.zeros(len(r))
    for d in range(1, isqrt(n)+1):
        idx = np.flatnonzero((r % d == 0) & (r > d*d))
        x = log(d)/lr[idx]
        direct[idx] += (mu[d]-mu[r[idx]//d])*(0.5-x-profile(x,h))
    assert np.max(np.abs(G-direct)) < 1e-12
    ordinary = np.array([np.sum(w*H) for w in ss])
    actual = np.array([np.sum(w*c*prime[r]) for w,c in zip(ss,cc)])
    err = np.array([np.sum(w*c*G) for w,c in zip(ss,cc)])
    assert np.allclose(ordinary-np.sum(blocks, axis=0)+err, actual, atol=1e-7)
    assert ordinary.min() > 0 and actual[1] == actual[2] == 0
    norm = np.sum(np.abs(blocks), axis=0)/ordinary
    mass = np.array([np.sum(w*c*np.abs(G)) for w,c in zip(ss,cc)])/ordinary
    print(n, h, 'D/O', norm.round(5), '|G|/O', mass.round(5), 'P/O', round(actual[0]/ordinary[0],5))


if __name__ == "__main__":
    cases = (100000, 120120, 500000, 510510, 1000000, 1000002, 2000000, 2042040)
    tables_n = tables(max(cases))
    for n in cases:
        for h in (1/16,1/32):
            test(n,h,*tables_n)
