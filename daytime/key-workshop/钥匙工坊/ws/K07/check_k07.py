"""Finite illustration only. No external data or local imports."""
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from math import gcd, isqrt

N = 10**6
prime = np.ones(N + 1, dtype=bool)
prime[:2] = False
for d in range(2, isqrt(N) + 1):
    if prime[d]:
        prime[d*d::d] = False
p = np.flatnonzero(prime)
pair = prime & prime[::-1]
rep = p[(~pair[p]) | (2*p < N)]
eps = np.zeros(N+1, dtype=np.int64)
eps[rep] = 2*np.random.Generator(np.random.PCG64(7007)).integers(2, size=len(rep)) - 1
lo = rep[pair[rep]]
eps[N-lo] = -eps[lo]
eps[N//2] = -int(prime[N//2])
u = eps == 1
assert np.array_equal(np.abs(eps), prime.astype(int)) and not np.any(u & u[::-1])
print("N, P, U, ordered P+P, 2U+P, 2U+2U", N, len(p), u.sum(), pair.sum(),
      2*(u & prime[::-1]).sum(), 4*(u & u[::-1]).sum())

# For each residue take max minus min of all prefix sums, including 0.
def ap_max(delta, q):
    a = np.pad(delta, (0, (-len(delta)) % q)).reshape(-1, q).cumsum(axis=0)
    return int((np.maximum(0, a.max(axis=0))-np.minimum(0, a.min(axis=0))).max())

print("AP maximum (error,q)", max((ap_max(eps,q), q) for q in range(1,129)))
dv = pair*eps
print("V unweighted AP max", max((ap_max(dv,q), q) for q in range(1,129)))

# Exact infinity-to-one norm by all row signs up to global sign.
for M in (4, 8, 16, 32):
    K = N//(8*M)
    m = np.arange(M, 2*M)
    k = np.arange(K, 2*K)
    z = N-m[:,None]*k
    a = eps[z]
    assert not np.any(dv[z])
    rows = a[np.any(a, axis=1)]
    rows = rows[:,np.any(rows, axis=0)].astype(float)
    r = len(rows)
    assert 0 < r <= 16
    vals = []
    for i in range(0, 1 << (r-1), 256):
        j = np.arange(i, min(i+256, 1 << (r-1)))
        signs = 1. - 2.*((j[:,None] >> np.arange(r)) & 1)
        vals.extend(np.abs(signs @ rows).sum(axis=1).astype(int).tolist())
    print("M,K,active rows, mass, fixed ones abs, sign mean, norm",
          M, K, r, int(prime[z].sum()), abs(a.sum()), np.mean(vals), max(vals))

# J restricted to primes.
lp = np.log(p)
print("Jp/N for P, 2U, normalized reflection and 1+lambda",
      0., (lp @ lp)/N, (lp @ lp)/N, (lp @ lp)/N)
print("weighted R(P)/N and mixed R(2U,P)/N")
w = np.zeros(N+1)
w[p] = lp
print((w @ w[::-1])/N, ((2*w*u) @ w[::-1])/N)

# Sparse modification. Leave every unpaired prime unchanged.
v = w*(1+pair*eps)
assert not np.any(v*v[::-1])
print("V mixed, self, J/N, diagonal difference/N", (v @ w[::-1])/N,
      (v @ v[::-1])/N, np.sum((v-w)**2)/N, (v @ v-w @ w)/N)
print("2U diagonal difference/N", ((2*w*u) @ (2*w*u)-w @ w)/N)

# Finite check of the moving cutoff and the absolute sum. D=1000 only here.
D = 1000
mu = np.ones(N+1, dtype=np.int8)
phi = np.arange(N//D+1)
for t in p:
    mu[t::t] *= -1
    if t*t <= N:
        mu[t*t::t*t] = 0
    if t <= N//D:
        phi[t::t] -= phi[t::t]//t
m = N-p
order = np.argsort(m)
z = m[order]
small = np.zeros(N+1)
for d in range(1,D+1):
    small[d::d] -= mu[d]*np.log(d)
for name, f in (("P",w), ("2U",2*w*u), ("V",v)):
    sf = ((mu[m]**2)*small[m]) @ f[p]
    h = f[p[order]]*mu[z]
    hs = np.cumsum(h[::-1])[::-1]
    hls = np.cumsum((h*np.log(z))[::-1])[::-1]
    total, E, raw = 0., 0., 0.
    for k in range(1,N//D+1):
        if not mu[k]:
            continue
        t = np.arange(k*(D+1), N, k)
        term = np.sum(f[N-t]*mu[t]*np.log(t/k))
        total -= mu[k]*term
        if gcd(k,N) == 1:
            i = np.searchsorted(z,k*D,side="right")
            c = (hls[i]-np.log(k)*hs[i])/phi[k] if i<len(h) else 0.
            E += abs(term-c)
            if k>1:
                raw += abs(term)
    assert abs((sf + total)-(f @ w[::-1])) < 1.e-5
    print(name,"S1/N, S2/N, E/N, abs raw k>1/N",sf/N,total/N,E/N,raw/N)
