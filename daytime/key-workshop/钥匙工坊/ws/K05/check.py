"""Finite test. Run with OMP_NUM_THREADS=1 and Python -B."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import math
import numpy as np

targets = [2**j + h for j in (20, 22, 24) for h in (0, 2, 8)]
limit = max(targets)
prime = np.ones(limit + 1, dtype=bool)
prime[:2] = False
for p in range(2, math.isqrt(limit) + 1):
    if prime[p]:
        prime[p*p::p] = False
P = np.flatnonzero(prime)
mu = np.ones(limit + 1, dtype=np.int8)
mu[0] = 0
for p in P:
    mu[p::p] *= -1
    if p*p <= limit:
        mu[p*p::p*p] = 0
for k in range(1, 1001):
    assert sum(int(mu[d]) for d in range(1,k+1) if k%d == 0) == int(k == 1)

def test(n, D):
    rng = np.random.default_rng(n)
    p = P[P < n]
    p = p[n % p != 0]
    m = n - p
    # On a nontrivial prime pair choose exactly one. Drop fixed points.
    keep = rng.integers(0, 2, n+1, dtype=np.int8)
    r = p[(p < m) & prime[m]]
    keep[n-r] = 1 - keep[r]
    keep[n//2] = 0
    assert not np.any(prime[m] & (keep[p] * keep[m] != 0))
    good = mu[m] != 0
    p, m = p[good], m[good]
    logp = np.log(p)
    w = np.zeros(n+1)
    w[m] = logp
    twist = np.zeros(n+1)
    twist[m] = logp * mu[m]
    twist_u = np.zeros(n+1)
    twist_u[m] = logp * 2*keep[p] * np.where(prime[m], 1-4*keep[m], mu[m])
    H, sums, sq = 0., np.zeros(2), np.zeros(2)
    collar = np.zeros(n+1)
    head = np.zeros(n+1)
    for d in range(1, math.isqrt(n)+1):
        if not mu[d] or math.gcd(n,d) > 1:
            continue
        s = slice(d*d, n, d)
        x = np.arange(d*d, n, d)
        nonzero = w[s] != 0
        x = x[nonzero]
        f = .5*np.log(x / (d*d))
        if d <= D:
            H += 1/d
            head[x] += mu[d] * f
            B = np.array([np.sum(f*twist[x]), np.sum(f*twist_u[x])])
            sums += mu[d]*B
            sq += d * B**2
        else:
            collar[x] += mu[d]*f
    rows = []
    for i, (v, sign) in enumerate(((np.ones(len(m)), mu[m]), (2*keep[p], np.where(prime[m],1-4*keep[m],mu[m])))):
        W = v*logp
        A = np.sum(W*head[m])
        err = W*(1-sign)*collar[m]
        C = np.sum(np.abs(err))
        R = np.sum(W*prime[m]*np.log(m)*(1 if i==0 else 2*keep[m]))
        assert A > 0 and abs(R-(A-sums[i]+np.sum(err))) < 1e-7*n
        Q = math.sqrt(H*sq[i])
        rows.append([A/n,Q/A,C/A,(Q+C)/A,R/n])
    print(n,D,*(f"{x:.6f}" for row in rows for x in row),flush=True)

for tag in ("half","theory"):
    print(tag, "N D A/N Q/A C/A (Q+C)/A R/N | same five for U")
    for n in targets:
        D = math.isqrt(n)//2 if tag == "half" else int(math.sqrt(n)*math.exp(-math.log(n)**(1/40)))
        test(n,D)
