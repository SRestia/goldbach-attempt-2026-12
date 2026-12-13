"""Fixed-center first-block diagnostics. Run with Python -B. CSV to stdout."""
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import math
import numpy as np

def signs(rng, n):
    return 2 * rng.integers(2, size=n, dtype=np.int8) - 1

def extend(x, primes):
    # f(n) = product of the prime signs, with multiplicity.
    y = x.copy()
    for p in primes:
        if p*p >= len(x):
            break
        if x[p] < 0:
            d = int(p)
            while d < len(x):
                y[d::d] *= -1
                d *= int(p)
    # x had 1 at every composite. First replace the small-prime contribution
    # at the small primes themselves, then insert large prime multiples.
    small = primes[primes.astype(np.int64)**2 < len(x)]
    y[small] = x[small]
    for p in primes[len(small):]:
        if p*2 >= len(x):
            break
        if x[p] < 0:
            y[2*p::p] *= -1
    return y

def run(k):
    n = 1 << k
    rng = np.random.default_rng(40400+k)
    L = math.log(n)
    z = math.exp(.35*L**.8)
    isp = np.ones(n, bool)
    isp[:2] = False
    sq = np.ones(n, bool)
    rough = np.ones(n, bool)
    for p in range(2, math.isqrt(n-1)+1):
        if isp[p]:
            isp[p*p::p] = False
            sq[p*p::p*p] = False
            if p <= z:
                rough[p::p] = False
    primes = np.flatnonzero(isp)
    neg = np.ones(n, np.int8)
    neg[primes] = -1
    mu = extend(neg, primes)*sq
    assert all(mu[t] == -mu[t//p] if t%(p*p) else mu[t] == 0
               for p in primes[:10] for t in range(int(p), 5000, int(p)))
    assert np.all(mu[primes] == -1)
    assert sum(int(mu[i]) * ((n-1)//i) for i in range(1, n)) == 1
    m = primes[primes<n//2]
    r = n-m
    logp = np.log(m)
    gp = isp[r]
    M = .6601618158468696*n/L  # twin prime constant, n a power of 2
    a = np.arange(1 << (k//2-2), 1 << (k//2-1))
    grid = n-a[:,None]*a
    lam = np.zeros(2*a[0])
    for p in primes:
        if p >= len(lam):
            break
        d = int(p)
        while d < len(lam):
            lam[d] = math.log(p)
            d *= int(p)
    lam = lam[a]
    rr = slice(n-1,n//2,-1)
    def draw():
        x = np.ones(n, np.int8)
        x[primes] = signs(rng,len(primes))
        return x
    eps = extend(draw(),primes)
    vec = eps[a].astype(float)
    def report(tag, twist, c):
        F = (twist*rough).astype(np.int8)
        source = c[m]*logp if c is not None else logp
        pairs = (source[gp] @ c[r[gp]])/M if c is not None else logp[gp].sum()/M
        first = .5*(source @ F[r])/M
        mat = F[grid].astype(float)
        gram = mat @ mat.T
        np.fill_diagonal(gram,0)
        R = np.abs(gram).sum(axis=1).max()/len(a)**2
        Z = vec @ mat @ vec/np.linalg.norm(mat)
        wg = (mat*lam) @ mat.T
        np.fill_diagonal(wg,0)
        Rw = np.abs(wg).sum(axis=1).max()/len(a)**2
        Zw = vec @ (mat*lam) @ vec/np.linalg.norm(mat*lam)
        v = F[rr].astype(np.float64)
        peak = max(np.max(np.abs(v[:len(v)//q*q].reshape(-1,q).sum(axis=0)
                         +np.pad(v[len(v)//q*q:],(0,q-len(v)%q)))) for q in range(1,33))/np.linalg.norm(v)
        print(f"{n},{z:.2f},{tag},{pairs:.5f},{first:.5f},{R:.6f},{Z:.3f},{peak:.3f},{Rw:.6f},{Zw:.3f}",flush=True)
    report("mu",mu,None)
    for independent in (False,True):
        x = draw()
        if not independent:
            x[r[gp]] = -x[m[gp]]
            assert not np.any((x[m[gp]]==1)&(x[r[gp]]==1))
        c = 1+extend(x,primes)
        report("half" if independent else "U",sq.astype(np.int8)-c*(sq.astype(np.int8)-mu),c)
    g = extend(draw(),primes)*sq
    report("random",g,None)
    # Simplified dense model with X_{p,q}=1, all reflected primes planted.
    high = primes[primes>n//2]
    g[high] = eps[n-high]
    report("plant",g,None)

print("N,z_cutoff,model,P_over_M,B0_over_M,R,Z,peak,R_lambda,Z_lambda")
for k in (20,22,24):
    run(k)
