"""K22. Run with D:/anaconda/python.exe -B check.py in this directory."""
import os
from math import comb, ceil, log
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
import mpmath as mp

mp.mp.dps = 60
ns = [10**k + i for k in range(4, 8) for i in (0, 2, 6, 30, 210)]
N = max(ns)
R = mp.mpf(5) / 4
B = 13
prime = np.ones(N + 1, dtype=bool)
prime[:2] = False
for p in range(2, 1 + int(N**0.5)):
    if prime[p]:
        prime[p*p::p] = False
omega = np.zeros(N + 1, dtype=np.int8)
for p in np.flatnonzero(prime):
    d = int(p)
    while d <= N:
        omega[d::d] += 1
        d *= int(p)


def mask(n):
    keep = np.ones(n+1, dtype=bool)
    keep[:2] = keep[-2:] = False
    for p in np.flatnonzero(prime[:B+1]):
        keep[::p] = False
        keep[n%p::p] = False
    t = n
    for p in range(2, 1+int(n**0.5)):
        if t % p == 0:
            keep[::p] = False
            while t % p == 0:
                t //= p
    if t > 1:
        keep[::t] = False
    return np.flatnonzero(keep)


def score(single, joint, K, mixed=None):
    # Polynomial coefficients in z, with denominator (#eligible primes)^2.
    M = sum(single)
    mean = mp.mpf(sum(i*x for i,x in enumerate(single))) / M
    base = np.convolve(single, single).tolist()
    c = [mp.mpf(M*(joint[i] if i < len(joint) else 0)-x)/single[0]**2
         for i,x in enumerate(base)]
    # Shift to z = 1 + h, then multiply by exp(-2*mean*(1+h)).
    for j in range(len(c)-1):
        for i in range(len(c)-1, j, -1):
            c[i-1] += c[i]
    if mixed is not None:
        # Independent formula using only composite/composite mixed terms.
        for k, value in enumerate(c):
            num = sum(comb(i,j)*comb(h,k-j)*(M*mixed[i,h]-single[i]*single[h])
                      for i in range(1,len(single)) for h in range(1,len(single))
                      for j in range(1,k))
            assert abs(value-mp.mpf(int(num))/single[0]**2) < mp.mpf('1e-45')
    e = [mp.exp(-2*mean)]
    for k in range(1, K+1):
        e.append(e[-1]*(-2*mean)/k)
    a = [R**k * sum(c[j]*e[k-j] for j in range(min(k+1,len(c))))
         for k in range(K+1)]
    def partial(last):
        return abs(a[0])+abs(a[1])/R+mp.sqrt(mp.fsum(x*x for x in a[2:last+1]))/(R*mp.sqrt(R*R-1))
    return partial(K), next((k for k in range(2,K+1) if partial(k) > .5), 0)


print("n K size primes pair_ratio true U_demo selberg reflection iid U_mark U_mark_cross", flush=True)
for n in ns:
    K = ceil(50*log(log(n)))
    m = mask(n)
    assert np.array_equal(m, n-m[::-1])
    x = omega[m]-1
    y = x[::-1]
    single = np.bincount(x).tolist()
    # Keep one random endpoint per two-prime orbit, thin singletons by half.
    # This is a no-pair control, not a discrepancy certificate.
    u = np.random.default_rng(n).integers(0,2,len(x),dtype=np.int8)
    iid = np.where(x == 0, 2*u, 1)
    both = (x == 0) & (y == 0)
    left = both & (m < n-m)
    u[left[::-1]] = 1-u[left][::-1]
    u[2*m == n] = 0
    b = np.where(x == 0, 2*u, 1)
    assert not np.any((b*b[::-1])[both])
    print(n, K, len(m), single[0], "%.6f"%(both.sum()*len(m)/single[0]**2), end=" ")
    s = len(single)
    mixed = np.bincount(x.astype(int)*s+y, minlength=s*s).reshape(s,s)
    for j,g in enumerate([np.ones_like(x), b*b[::-1], 2*(x%2), 2*((x+y)%2), iid*iid[::-1]]):
        joint = np.bincount(x+y, weights=g).astype(np.int64).tolist()
        value, cross = score(single,joint,K,mixed if j==0 else None)
        print("%.7f"%value, end=" ")
    mark = x + ((x==0) & (u==0))
    s = int(mark.max())+1
    mixed = np.bincount(mark.astype(int)*s+mark[::-1], minlength=s*s).reshape(s,s)
    value, cross = score(np.bincount(mark).tolist(), np.bincount(mark+mark[::-1]).tolist(), K, mixed)
    print("%.7f"%value, cross, flush=True)

