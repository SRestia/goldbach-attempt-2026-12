"""W01 finite check. Only writes to stdout. Python 3 + numpy."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import math
import numpy as np


def sieve(n):
    prime = np.ones(n, dtype=bool)
    prime[:2] = False
    for p in range(2, math.isqrt(n - 1) + 1):
        if prime[p]:
            prime[p*p::p] = False
    ps = np.flatnonzero(prime)
    mu = np.ones(n, dtype=np.int8)
    mu[0] = 0
    for p in ps[ps <= math.isqrt(n - 1)]:
        mu[p::p] *= -1
        mu[p*p::p*p] = 0
    # At most one factor > sqrt(n-1). Multiply the signs for its multiples.
    for k in range(1, math.isqrt(n - 1) + 1):
        big = ps[np.searchsorted(ps, math.isqrt(n - 1)+1):np.searchsorted(ps,(n-1)//k+1)]
        mu[big*k] *= -1
    return prime, ps, mu


def check(n):
    prime, ps, mu = sieve(n)
    rng = np.random.default_rng(n)
    w = np.zeros(n, dtype=np.int8)
    w[ps] = 2*rng.integers(0, 2, ps.size, dtype=np.int8)
    lower = ps[(2*ps < n) & prime[n-ps]]
    w[n-lower] = 2 - w[lower]
    w[n//2] = 0
    assert not np.any(w[ps]*w[n-ps])
    log = np.zeros(n)
    log[1:] = np.log(np.arange(1,n))
    theta = log*prime
    fake = theta*w
    # Phi via convolution over p^j. Small bases by slicing, large ones by cofactor.
    defect = log.copy()
    r = math.isqrt(n-1)
    for p in ps[ps <= r]:
        a = int(p)
        while a < n:
            defect[a::a] -= fake[p]
            a *= int(p)
    for k in range(1,r+1):
        big = ps[np.searchsorted(ps,r+1):np.searchsorted(ps,(n-1)//k+1)]
        defect[big*k] -= fake[big]
    # For prime-supported weights the defect is completely additive on these products.
    phi_u = sum(np.abs(defect[2:]+b).sum() for b in
                (defect[2], defect[3], defect[2]+defect[3]))
    # Check the shortcut against the literal definition on the first row.
    if n == 10000:
        direct = np.zeros(6*n)
        for p in ps:
            a = int(p)
            while a < 6*n:
                direct[a::a] += fake[p]
                a *= int(p)
        literal = sum(np.abs(np.log(t)-direct[t]).sum()
                      for t in (b*np.arange(2,n) for b in (2,3,6)))
        assert abs(literal-phi_u) < 1e-7
    del defect
    power = np.zeros(n)
    for p in ps[ps <= r]:
        a = int(p)**2
        while a < n:
            power[a] = log[p]
            a *= int(p)
    tot = np.arange(r+1)
    for p in ps[ps <= r]:
        tot[p::p] -= tot[p::p]//p
    B = 0.
    err = np.zeros((2,2))
    mix = np.zeros(2)
    restored = np.zeros(n)
    for d in range(1,r+1):
        s = slice(d+1, (n-1)//d+1)
        idx = slice(d*(d+1),n,d)
        L = (log[s] - log[d])*0.5
        restored[idx] += (mu[d]-mu[s])*L
        I = (n*math.log(math.sqrt(n)/d) - (n-d*d)*0.5)/tot[d] if math.gcd(n,d)==1 else 0.
        B += mu[d]*I
        for i,f in enumerate((theta,fake)):
            vals = L*f[:0:-1][d*(d+1)-1::d]
            a = mu[d]*vals.sum()
            t = (mu[s]*vals).sum()
            err[i] += (abs(a-mu[d]*I), abs(t))
            mix[i] += a-t
    dif = np.max(np.abs(restored-theta-power))
    assert dif < 1e-9
    for i,f in enumerate((theta,fake)):
        assert abs(mix[i] - np.dot(f[1:],(theta+power)[:0:-1])) < 1e-6
    print(n, 'B/n E/n T/n EU/n TU/n PhiU/n mix/n mixU/n maxerr',
          *('%.7g'%v for v in [B/n, *err.ravel()/n,phi_u/n,*mix/n,dif]),flush=True)


if __name__ == '__main__':
    for n in (10000, 100000, 1000000, 2**20, 999990, 2**23, 10000000, 10000002):
        check(n)
