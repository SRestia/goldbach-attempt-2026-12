"""W05. Run with OMP_NUM_THREADS=1 and python -B. No file output."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import math
import numpy as np


def sieve(n):
    prime = np.ones(n, dtype=bool)
    prime[:2] = False
    for p in range(2, math.isqrt(n-1)+1):
        if prime[p]:
            prime[p*p::p] = False
    return np.flatnonzero(prime)


def trial(n, primes):
    x = n//2
    h = int(n**(1/7))
    while (h+1)**7 <= n:
        h += 1
    assert h**7 <= n < (h+1)**7
    h = max(h, int(math.sqrt(n)/math.log(n)**4))
    p = primes[primes < n]
    div = p[n % p == 0]
    c = np.prod(div/(div-1))
    mask = np.ones(x, dtype=bool)
    for q in div:
        mask[::q] = False
    mask[:h+1] = False
    b = np.flatnonzero(mask)
    smallp = p[p < x]
    base = smallp[mask[smallp]]
    logbase = np.log(base)
    power = np.zeros(x)
    for q in p[p*p < x]:
        v = int(q)**2
        while v < x:
            power[v] = math.log(q)
            v *= int(q)
    theta = np.zeros(n)
    theta[p] = np.log(p)
    lam = power + theta[:x]
    ds = np.flatnonzero(lam[:(x+1)//2])
    ds = ds[np.gcd(ds,n) == 1]
    # Independent bits on unordered reflection orbits, even for singletons.
    rng = np.random.default_rng(n)
    bits = rng.integers(0,2,x,dtype=np.int8)
    u = theta.copy()
    u[:x] *= 2*bits
    u[x] = 0
    u[x+1:] *= 2*(1-bits[:0:-1])
    scale = c*x

    def measure(f):
        z = np.zeros(x)
        z[b] = f[n-b] - c
        w = f[:x]+power
        w[:h+1] = lam[:h+1]
        # Only proper multiples, starting at 2d.
        terms = np.array([w[d]*z[2*d::d].sum() for d in ds])
        total = pos = 0.
        low = h
        while low < x//2:
            block = terms[(low < ds) & (ds <= 2*low)]
            s = np.r_[0., np.cumsum(block)]
            total += np.ptp(s)
            pos += (s-np.minimum.accumulate(s)).max()
            low *= 2
        # Exact complete-graph quadratic form.
        e = f[base]-logbase
        m = len(base)
        defect = ((m-2)*(e@e)+e.sum()**2)/((m-2)*(logbase@logbase))
        pair = f[n-b]@f[b]
        rhs = c*f[b].sum() + z[b]@np.log(b) - terms.sum() - z@power
        if f is theta:
            assert abs(pair-rhs)/scale < 1e-10
        else:
            assert pair == 0 and defect >= 1-1e-12
            # Independently recover the missing term by summing over primes.
            err = sum(v*z[q::q].sum() for q,v in zip(base,e))
            assert abs(pair-rhs-err)/scale < 1e-10
        return np.array([total/scale,pos/scale,defect,pair/scale,rhs/scale])
    return np.r_[measure(theta),measure(u)]


if __name__ == "__main__":
    cases = [10**j for j in range(4,8)] + [2**j for j in (14,17,20,23)]
    cases += [30030,510510,9699690,2*5*7*11*13*17*19*23]
    cases += [1000000+2*i for i in range(50)]
    cases = sorted(set(cases))
    primes = sieve(max(cases))
    print("sum to 1000",sum(math.log(q)/(q-1)**2 for q in primes if 2<q<=1000))
    print("n    true: abs pos K R rhs   U: abs pos K R rhs")
    rows = []
    for n in cases:
        row = trial(n,primes)
        print(n,*(f"{v:.6f}" for v in row),flush=True)
        rows.append(row)
    rows = np.array(rows)
    for v in (0,1,5,6):
        print("max",v,cases[rows[:,v].argmax()],rows[:,v].max(),"above .60",sum(rows[:,v]>.60))
    print("samples",len(rows),"min U rhs",rows[:,9].min(),"min U K",rows[:,7].min())
