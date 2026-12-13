"""K03. Run with Python -B. Only stdout. Random mask averages are exact in law."""
import os
for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np
from math import isqrt, sqrt, gcd


def root(x, k):
    z = round(x**(1/k))
    while z**k > x:
        z -= 1
    while (z+1)**k <= x:
        z += 1
    return z


def run(k):
    x = 2**k
    A, V, R = (root(x, j) for j in (8, 3, 4))
    prime = np.ones(x+1, dtype=bool)
    prime[:2] = False
    for p in range(2, isqrt(x)+1):
        if prime[p]:
            prime[p*p::p] = False
    ps = np.flatnonzero(prime)
    w = np.zeros(x+1)
    w[ps] = np.log(ps)
    del prime
    la = w[:x//(V+1)+1].copy()
    for p in ps:
        t = int(p)**2
        if t >= la.size:
            break
        while t < la.size:
            la[t] = w[p]
            t *= int(p)
    rows = np.flatnonzero(la)
    rows = rows[rows>A]
    H = (la[rows]/rows).sum()
    mu = np.ones(V+1, dtype=int)
    phi = np.arange(V+1)
    for p in ps[ps<=V]:
        mu[p::p] *= -1
        mu[p*p::p*p] = 0
        phi[p::p] -= phi[p::p]//p
    beta = np.zeros(x//(A+1)+1, dtype=np.float64)
    for d in range(1,V+1):
        beta[d::d] += mu[d]
    assert not beta[2:V+1].any()
    # Ramanujan c_q(t)=sum_{d|gcd(t,q)} d mu(q/d)
    coef = np.zeros(R+1)
    for d in range(1,R+1):
        for q in range(d,R+1,d):
            coef[d] += d*mu[q]*mu[q//d]/phi[q]
    f = w.copy()
    for d in range(1,R+1):
        f[d::d] -= coef[d]
    for t in range(1,21):
        val = sum(mu[q] * mu[q//gcd(t,q)]/phi[q//gcd(t,q)] for q in range(1,R+1))
        assert abs(w[t]-f[t]-val) < 1e-10
    vals, raw = [], []
    print("k A V R n D K_unmasked K random_RMS_K abs_rows prime_gate_lower")
    base = ((x//2+2, 2*(37*x//100), 210*(x//262), x-2, x) if k!=23 else
            tuple(d*(x//d) for d in (2310,30030,510510,2002))+(x-2,))
    stress = (9699690,15315300,16777110,16756740,16336320) if k==24 else ()
    for n in base+stress:
        restricted = beta.copy()
        for p in ps[ps<=isqrt(n)]:
            if n%p==0:
                restricted[p::p] = 0
        rem = n
        for p in ps[ps<=isqrt(n)]:
            while rem%p==0:
                rem //= p
        if rem>1:
            restricted[rem::rem] = 0
        D = noise = W = initial = 0.
        for a in rows:
            end = (n-1)//a
            if end <= V:
                break
            ix = slice(n-a*(V+1),0,-a)
            initial += a*la[a]*(beta[V+1:end+1] @ f[ix])**2
            if gcd(a,n)>1:
                continue
            b = restricted[V+1:end+1]
            T = b @ f[ix]
            D += a*la[a]*T*T
            u = b*w[ix]
            noise += a*la[a]*(u@u)
            W += la[a]*abs(T)
        K = sqrt(H*D)/n
        assert W/n <= K+1.e-10
        K0 = sqrt(H*initial)/n
        vals.append(K)
        raw.append(K0)
        print(k,A,V,R,n,*("%0.7f"%v for v in (D/x**2,K0,K,sqrt(H*(D+noise))/n,W/n,w[1:n].sum()/n)),flush=True)
    print("holdout" if k==23 else "base", "median and max, raw then restricted",np.median(raw[:5]),max(raw[:5]),np.median(vals[:5]),max(vals[:5]))


if __name__ == "__main__":
    for k in (18,20,22,24,23):
        run(k)
