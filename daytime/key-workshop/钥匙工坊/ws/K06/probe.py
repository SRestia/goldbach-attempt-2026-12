"""Test the (a,b)=(1,1) line, with a few other small cofactor pairs.
Run with OMP_NUM_THREADS=1 and -B. No input files or output files.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import math
import numpy as np
from scipy.sparse import csr_matrix


def sieve(n):
    isprime = np.ones(n+1, dtype=bool)
    isprime[:2] = False
    for p in range(2, math.isqrt(n)+1):
        if isprime[p]:
            isprime[p*p::p] = False
    primes = np.flatnonzero(isprime)
    mu = np.ones(n+1, dtype=np.int8)
    mu[0] = 0
    for p in primes[primes <= n//2]:
        mu[p::p] *= -1
        if p*p <= n:
            mu[p*p::p*p] = 0
    mu[primes[primes > n//2]] = -1
    for k in range(1, min(n,10000)+1):
        assert sum(int(mu[d])+(int(mu[k//d]) if k != d*d else 0)
                   for d in range(1,math.isqrt(k)+1) if k%d==0) == (k==1)
    if n >= 1000000:
        assert mu[:1000001].sum() == 212
    return mu, primes, isprime


def line(c, n, a, b, D, R):
    g = math.gcd(a, b)
    if n % g:
        return 0., 0., 0.
    step = b//g
    first = D+1 + ((n//g)*pow(a//g, -1, step) - D-1) % step
    d = np.arange(first, (n-b*(R+1))//a + 1, step)
    e = (n-a*d)//b
    z = c[d]*c[e]
    t = z.sum()/n
    diag = (z@z)/n**2
    return t, diag, t*t-diag


def measure(c, n, D, R):
    vals = [line(c,n,a,b,D,R) for a,b in [(1,1),(1,2),(2,1),(2,2),(1,3),(3,1),(3,3)]]
    return np.array([*vals[0], sum(i[2] for i in vals[1:])])


def full_test(c,n,D,R):
    # Rows indexed by cofactors. Columns are the common additive variable x.
    def build(lo, hi, reflected=False):
        rows = np.arange(1, (n-1)//(lo+1)+1)
        sizes = np.minimum((n-1)//rows, hi) - lo
        ptr = np.r_[0, sizes.cumsum()]
        d = np.arange(ptr[-1])-np.repeat(ptr[:-1],sizes)+lo+1
        x = np.repeat(rows,sizes)*d
        if reflected:
            x = n-x
        return csr_matrix((c[d],x,ptr),shape=(len(rows),n))
    def energy(a,b):
        t = (a@b.T).toarray()
        diag = (a.power(2)@b.power(2).T).toarray()
        w = np.lcm.outer(np.arange(1,t.shape[0]+1),np.arange(1,t.shape[1]+1))/n**2
        return np.array([(w*t**2).sum(),(w*diag).sum(),(w*(t**2-diag)).sum(),t.sum()/n])
    # Symmetry exchanges the two mixed regions.
    big = build(D,n)
    mid = build(R,D)
    back = build(R,n,True)
    a = energy(big,back)
    del big,back
    b = energy(mid,build(D,n,True))
    all_div = np.zeros(n)
    for k in range(1,(n-1)//(R+1)+1):
        all_div[k*(R+1)::k] += c[R+1:(n-1)//k+1]
    narrow = np.asarray(mid.sum(axis=0)).ravel()
    check = (all_div[1:]@all_div[:0:-1]-narrow[1:]@narrow[:0:-1])/n
    assert abs(check-a[3]-b[3]) < 1e-8
    return a+b


def probe(n, count):
    mu, primes, isprime = sieve(n)
    r = n**.499
    R, D = int(r), int(n**.502)
    p = primes[primes>D]
    pairs = (p < n-p) & isprime[n-p]
    lo = np.flatnonzero(pairs)
    hi = np.searchsorted(p, n-p[lo])
    assert np.all(p[hi] == n-p[lo]) and not isprime[n//2]
    lp = np.log(p)
    c = mu * np.log(r / np.maximum(1, np.arange(n+1)))
    true = measure(c,n,D,R)
    if n <= 2**18:
        print("full base", full_test(c,n,D,R))
    print(n, R,D, "base",true, "predicted mean paired T/N",true[0]-2*(lp[lo]@lp[hi])/n)
    gen = np.random.default_rng(n)
    for name in ("paired", "independent"):
        rows = []
        full = []
        for _ in range(count):
            signs = 2*gen.integers(0,2,size=p.size)-1
            if name == "paired":
                signs[hi] = -signs[lo]
            changed = c.copy()
            delta = signs*lp
            for k in range(1, n//(D+1)+1):
                if mu[k]:
                    end = np.searchsorted(p, n//k, side='right')
                    changed[k*p[:end]] += mu[k]*delta[:end]
            rows.append(measure(changed,n,D,R))
            if n <= 2**18:
                full.append(full_test(changed,n,D,R))
        if full:
            print("full",name,np.mean(full,axis=0), "off range",np.min(full,axis=0)[2],np.max(full,axis=0)[2])
        print(name, "mean",np.mean(rows,axis=0), "off range",np.min(rows,axis=0)[2],np.max(rows,axis=0)[2])


if __name__ == "__main__":
    np.set_printoptions(precision=7,suppress=True)
    for j in (18,20,22):
        probe(2**j, 8)
