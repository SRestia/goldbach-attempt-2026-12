"""K26, deterministic finite checks. Run with python -B."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from math import log, floor


def interval_range(a):
    s = np.cumsum(a)
    return int(s.max(initial=0) - s.min(initial=0))


def test(n):
    L = log(n)
    prime = np.ones(n+1, dtype=bool)
    prime[:2] = False
    for p in range(2, int(n**.5)+1):
        if prime[p]:
            prime[p*p::p] = False
    P = np.flatnonzero(prime)
    rng = np.random.default_rng(26+n)
    z = np.zeros(n+1, dtype=int)
    z[P] = 2*rng.integers(2, size=len(P))-1
    lo = P[(2*P < n) & prime[n-P]]
    z[n-lo] = -z[lo]
    if prime[n//2]:
        z[n//2] = -1
    assert not np.any((z == 1) & (z[::-1] == 1))

    # Every interval is a difference of two prefixes in the same class.
    # For q > n/ap the entire class has <= ap elements.
    ap = interval_range(z)
    q = 2
    while q*ap <= n:
        y = np.zeros((1+n//q+int(n%q != q-1), q), dtype=np.int32)
        y.ravel()[:n+1] = z
        y.cumsum(axis=0, out=y)
        ap = max(ap, int((y.max(axis=0, initial=0)-y.min(axis=0, initial=0)).max()))
        q += 1

    # Uniform bound for t in [0,1], by summing ranges of the coefficients.
    omega = np.zeros(n+1, dtype=int)
    squarefree = np.ones(n+1, dtype=bool)
    for p in P:
        b = int(p)
        while b <= n:
            omega[b::b] += 1
            b *= int(p)
        if p*p <= n:
            squarefree[p*p::p*p] = False
    extra = 0
    for d in range(1, floor(log(n+2))+1):
        I = P[((n-P) % (d*d) == 0) & (P < n)]
        m = (n-I)//(d*d)
        for q in range(1, floor(log(n+2))+1):
            for r in range(q):
                mask = I%q == r
                for use_mu in [False, True]:
                    if use_mu:
                        mask = mask & squarefree[m]
                    k, a = omega[m[mask]], z[I[mask]]
                    extra = max(extra, sum(interval_range(a[k==j]) for j in np.unique(k)))
    unit = n**.25/L**.125
    print(n, "AP", ap, "power bound", extra, "C", max(ap, extra)/unit)
    w = np.zeros(n+1)
    w[P] = np.log(P)
    u = (1+z)*w
    def counts(x, third):
        freq = np.fft.rfft(x, 3*n+1)
        R = np.fft.irfft(freq**2, 3*n+1)
        T = np.fft.irfft(freq**2*np.fft.rfft(third,3*n+1),3*n+1)
        assert abs(R[n]-x@x[::-1]) < 1e-6
        for p in [3,5]:
            assert abs(T[n+p]-R[p:n+p+1]@third[::-1]) < 1e-4
        print("R-/n R/n R+/n J/n", *(R[n-2:n+3:2]/n), (R[n]-(R[n-2]+R[n+2])/2)/n)
        return T[[n+3,n+5]]
    t, v, h = counts(w,w), counts(u,w), counts(u,u)
    print("T/n^2",t/n**2,"max rel 2U,3U",max(abs(v/t-1)),max(abs(h/t-1)))


for n in [30030,60060,120120]:
    test(n)
