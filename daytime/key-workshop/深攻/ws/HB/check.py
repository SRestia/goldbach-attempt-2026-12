"""HB half-interval sums. Run with python -B. No data files."""
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"
import math
import numpy as np


def chi(x):
    t = np.asarray(x, dtype=float) - 1
    u = np.clip(t, .001, .999)
    with np.errstate(over="ignore"):
        v = 1 / (1 + np.exp(1/(1-u)-1/u))
    return np.where(t <= 0, 1., np.where(t >= 1, 0., v))


def sieve(n):
    # index i represents 2*i+1
    prime = np.ones(n//2, dtype=bool)
    prime[0] = False
    for p in range(3, math.isqrt(n)+1, 2):
        if prime[p//2]:
            prime[p*p//2::p] = False
    mu = np.ones_like(prime, dtype=np.int8)
    pp = np.flatnonzero(prime)*2+1
    for prime_value in pp:
        p = int(prime_value)
        mu[p//2::p] *= -1
        if p*p < n:
            mu[p*p//2::p*p] = 0
    assert mu[:8].tolist() == [1,-1,-1,-1,0,-1,-1,1]
    return prime, mu, pp


def calculate(n, prime, mu, pp, c2):
    L = math.log(n)
    D = math.sqrt(n)/(4+(L/18)**4)
    H = L**.2
    s = 2*c2
    t = n
    for p in [2, *pp[:np.searchsorted(pp, math.isqrt(n)+1)]]:
        p = int(p)
        if t % p == 0:
            if p > 2:
                s *= (p-1)/(p-2)
            while t % p == 0:
                t //= p
    if t > 1:
        s *= (t-1)/(t-2)
    F = s*n/2
    p = pp[:np.searchsorted(pp, n//2)].astype(np.int32)
    p = p[n % p != 0]
    r = n-p
    pair = prime[r//2]
    rng = np.random.default_rng(n)
    flip = lambda: 2*rng.integers(0, 2, size=p.size, dtype=np.int8)
    u, a, b = flip(), flip(), flip()
    # On distinct prime pairs the U colours are opposite. Only larger prime
    # partners of these p's are queried. Midpoint is never used.
    W = np.log(p.astype(float))[:,None] * np.column_stack((np.ones_like(p),u,a))
    scale = np.column_stack((np.ones_like(p),2-u,b))
    mix = W[pair].T @ np.log(r[pair].astype(float))
    target = (W[pair]*scale[pair]).T @ np.log(r[pair].astype(float))
    assert target[1] == 0
    # Keep all prime-power terms until the check against the direct sum.
    power = np.zeros(3)
    for q in pp[:np.searchsorted(pp, math.isqrt(n)+1)]:
        q = int(q)
        v = q*q
        while v < n:
            j = np.searchsorted(p,n-v)
            if j < len(p) and p[j] == n-v:
                power += math.log(q)*W[j]
            v *= q
    wp = np.zeros(n//4+1, dtype=np.int32)
    wp[p//2] = np.arange(1,p.size+1,dtype=np.int32)
    A, A0 = np.zeros((2,3))
    raw, zero, blocks, centered = np.zeros((4,3,3))
    Y = W.T @ mu[r//2]
    for k in range(1,math.ceil(n/D)+1,2):
        if math.gcd(k,n) > 1:
            continue
        # odd complement k*b in (n/2,n), process in bounded chunks
        lo = (n//(2*k)+1)//2
        hi = ((n-1)//k+1)//2
        S = np.zeros(3)
        for start in range(lo,hi,400000):
            end = min(hi,start+400000)
            first = n//2-(k+1)//2-k*start
            sl = wp[first::-k][:end-start]
            ii = np.flatnonzero(sl)
            idx = sl[ii]-1
            j = start+ii
            if k < 2*D and mu[k//2]:
                alpha = float(chi(k/D))*mu[k//2]
                A0 += alpha*W[idx].sum(axis=0)
                A += alpha*(W[idx].T @ np.log(2.*j+1))
            coeff = mu[j]*(1-chi((2.*j+1)/D))
            S += W[idx].T @ coeff
        low = float(chi(math.log(k)/H))
        small = float(chi(k/D))
        frac = np.array([low, small-low, 1-small])[:,None]
        assert frac.min() >= -1e-12
        zero += frac*S
        raw += frac*S*math.log(k)
        blocks += frac*abs(S)*math.log(k)
        centered += frac*abs(S)*abs(math.log(k)-L/2)
    assert max(abs(A0+zero.sum(axis=0))) < 1e-4
    assert max(abs(A+raw.sum(axis=0)-mix-power)) < 1e-4
    delta = target-mix-power
    ac = A-L/2*A0
    bc = raw-L/2*zero
    bc[0] += delta
    assert max(abs(ac+bc.sum(axis=0)-target)) < 1e-4
    print(f"N={n} D={D:.2f} H={H:.3f} F={F:.2f} pairs={pair.sum()}")
    print("All columns divided by F. lowc includes delta; abscenter excludes it.")
    print("model A low bulk edge delta target (Y*L/2) power Ac lowc bulkc edgec absraw abscenter")
    for col,name in enumerate(("P","U","I")):
        row = [A[col],*raw[:,col],delta[col],target[col],Y[col]*L/2,power[col],
               ac[col],*bc[:,col],blocks[:,col].sum(),centered[:,col].sum()]
        print(name,*(f"{x/F:.7f}" for x in row),flush=True)


if __name__ == "__main__":
    samples = (96996900,100000000,100000002)
    pr, mob, primes = sieve(max(samples))
    C2 = np.prod(1-1/(primes.astype(float)-1)**2)
    for N in samples:
        calculate(N,pr,mob,primes,C2)
