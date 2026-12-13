"""W04, numerical probes only. Run with python -B check.py."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import math
import sys
import numpy as np
import mpmath as mp

def probe(n):
    # Use all 2 <= m <= n-2.
    N = n - 3
    L = math.log(n)
    a, b = int(n**(1/3)), int(n**(2/3))
    while (a+1)**3 <= n: a += 1
    while (b+1)**3 <= n*n: b += 1
    assert a**3 <= n < (a+1)**3 and b**3 <= n*n < (b+1)**3
    isp = np.ones(n+1, bool)
    isp[:2] = False
    for p in range(2, math.isqrt(n)+1):
        if isp[p]: isp[p*p::p] = False
    primes = np.flatnonzero(isp)
    fac = [int(p) for p in primes if p <= math.isqrt(n)]
    small = [int(p) for p in primes if p <= b]
    pf = primes[n % primes == 0]
    mu = np.ones(b+1, dtype=np.int32)
    mu[0] = 0
    for p in small:
        mu[p::p] *= -1
        mu[p*p::p*p] = 0
    cr = np.ones(b+1)
    for p in small:
        cr[p::p] *= (p-1 if n % p == 0 else -1)
    cof = np.arange(n+1, dtype=np.int32)
    # Strip all primes <= sqrt(n), leaving at most one larger prime.
    for p in fac:
        h = p
        while h <= n:
            cof[h::h] //= p
            h *= p
    ispower = np.zeros(n+1,bool)
    for p in fac:
        h = p*p
        while h <= n:
            ispower[h] = True
            h *= p
    sl = slice(2,n-1)
    prime = isp[sl]
    pp = prime & prime[::-1]
    powers = ispower[sl] | ispower[sl][::-1]
    rng = np.random.default_rng(404+n)
    u = np.ones(N, np.int8)
    u[prime] = 2*rng.integers(0,2,prime.sum(),dtype=np.int8)
    k = np.flatnonzero(pp[:N//2])
    u[-1-k] = 2-u[k]
    if pp[N//2]: u[N//2] = 0
    w = u*u[::-1]
    assert not w[pp].any()
    print(f"n={n}  ordered={pp.sum()}  cutoff={a},{b}")
    # cumulative divisor blocks to disjoint blocks
    T = np.array([[1,0,0],[-1,1,0],[0,-1,1]],float)
    sums = []
    smooth = os.getenv("SMOOTH","1") == "1"
    cut = np.array([a,b])
    xlog = np.log(np.arange(1,b+1))/L
    C = np.clip(np.array([1.,2.])[:,None]-3*xlog,0.,1.)
    C = C*C*(3-2*C) if smooth else (np.arange(1,b+1)<=cut[:,None]).astype(float)
    for t in (.4,.8):
        s = t/L
        z = float(1/mp.zeta(1+s))
        x = primes.astype(float)**(-1-s)
        r = x[n%primes != 0]
        xp = pf.astype(float)**(-1-s)
        M = z*z*np.prod(1+(pf-1)*(xp/(1-xp))**2)*np.prod(1-(r/(1-r))**2)
        raw = 1-2*x+(n%primes == 0)*primes.astype(float)**(-1-2*s)
        assert abs(M/(z*z)-np.prod(raw/(1-x)**2)) < 1e-8
        # M truncates only the convergent correction product at n.
        v = mu[1:] * np.arange(1,b+1,dtype=float)**(-1-s)
        div = np.zeros((2,b+1))
        for h in range(1,b+1):
            div[:,h] = (v[h-1:b:h]*C[:,h-1::h]).sum(axis=1)
        main = np.zeros((3,3))
        main[:2,:2] = (div*cr) @ div.T
        mixed = v.copy()
        for p in small:
            mixed[p-1::p] *= (1-(p**(-s) if n%p==0 else 0))/(1-p**(-1-s))
        main[:2,2] = main[2,:2] = z*(C@mixed)
        main[2,2] = M
        main = N*(T @ main @ T.T)
        f = np.ones(n+1)
        for p in fac: f[p::p] *= 1-p**(-s)
        for j in range(2,n,250000):
            rem = cof[j:j+250000]
            f[j:j+250000] *= np.where(rem>1,1-rem.astype(float)**(-s),1.)
        # Verify an independent divisor expansion on a prefix.
        full = np.zeros(b+1)
        for d in range(1,b+1): full[d::d] += v[d-1]*d
        assert np.max(abs(full[1:]-f[1:b+1])) < 2e-13
        Y = np.zeros((3,n+1))
        for d in range(1,b+1):
            if mu[d]:
                y = v[d-1]*d
                if d<=a: Y[0,d::d] += y*C[0,d-1]
                Y[1,d::d] += y*(C[1,d-1]-C[0,d-1])
        Y[2] = f-Y[0]-Y[1]
        Y = Y[:,sl]
        obs,obs_u = np.zeros((3,3)),np.zeros((3,3))
        for j in range(0,N,16384):
            block = slice(j,j+16384)
            left,right = Y[:,block],Y[:,::-1][:,block]
            obs += np.einsum('ij,kj->ik',left,right)
            obs_u += np.einsum('ij,kj,j->ik',left,right,w[block])
        D = (obs-main)/(N*M)
        Du = (obs_u-main)/(N*M)
        F = f[sl]*f[sl][::-1]
        A, U = F.sum(), F@w.astype(float)
        drift = max(abs(A-obs.sum()),abs(U-obs_u.sum()))
        assert drift < 1.e-5, drift
        sums.append((A,U,F[powers].sum(), F[pp].sum()))
        print(f"  t={t} A/NM={A/(N*M):.7f} H={abs(D).sum():.7f} U/NM={U/(N*M):.7f} H_U={abs(Du).sum():.7f} NM={N*M:.6f} drift={drift:.2e}")
        print("   D", " ".join(f"{z:.7f}" for z in D[np.triu_indices(3)]))
        del Y,F,f
    c = (1+math.exp(-.2))**2*(1+math.exp(-.4))
    v1,v2 = np.array(sums)
    B = c*v1-v2
    assert B[0]-B[2] <= B[3]+1.e-6 and B[1] <= 2*c*v1[2]+1.e-6
    print(f"  ratios={v2[0]/v1[0]:.6f},{v2[1]/v1[1]:.6f} clean={B[0]-B[2]:.5f}  pp={B[3]:.5f}",flush=True)

if __name__ == "__main__":
    for n in list(map(int,sys.argv[1:])) or [100000,1000000,1048576,1021020,4000000,4194304,4084080,8000000,8388608,8168160,10000000,10000006,9699690]:
        probe(n)
