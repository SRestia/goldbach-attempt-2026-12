"""T3G. Deterministic first block experiment. Run with python -B test_energy.py."""
import math
import numpy as np

def sieve(n, z):
    # For r > 1 return R_z(r) mu(r), and R_z separately.
    rough = np.ones(n+1, dtype=bool)
    rough[0] = False
    prime = np.ones(math.isqrt(n)+1, dtype=bool)
    prime[:2] = False
    for p in range(2, math.isqrt(len(prime))+1):
        if prime[p]:
            prime[p*p::p] = False
    mu = np.ones(n+1, dtype=np.int8)
    rem = np.arange(n+1, dtype=np.int32)
    for p in np.flatnonzero(prime):
        if p <= z:
            rough[::p] = False
        else:
            mu[::p] *= -1
            mu[p*p::p*p] = 0
            rem[::p] //= p
    mu[rem > 1] *= -1
    mu[~rough] = 0
    return mu, rough

def experiment(n):
    L = math.log(n)
    z = math.exp(.35*L**.8)
    mu, rough = sieve(n, z)
    root = math.isqrt(n)
    # m=u*k<n/2, both u and k rough; the remaining half u>sqrt(n).
    cap = n//2-1
    us = np.flatnonzero(rough[:cap//(int(z)+1)+1])
    us = us[us>root]
    rows, terms, idx = [], [], []
    for k in np.flatnonzero(rough[:cap//(root+1)+1]):
        if k < 2:
            continue
        t = np.searchsorted(us, cap//k, side="right")
        r = n-k*us[:t]
        keep = np.flatnonzero(mu[r])
        rows.append(keep)
        terms.append(mu[r[keep]])
        idx.append(r[keep])
    rows, terms, idx = map(np.concatenate,(rows,terms,idx))
    count = np.bincount(rows, minlength=len(us))
    def square(signs):
        return np.bincount(rows, weights=signs, minlength=len(us))**2
    signed = square(terms)
    # Samples keep the same sign for repeated values of r.
    unique, inv = np.unique(idx, return_inverse=True)
    rng = np.random.default_rng(314159+n)
    sims = np.stack([square(2*rng.integers(0,2,len(unique),dtype=np.int8)[inv]-1)
                     for _ in range(64)])
    for name, end in [('full',n), ('core',int(n**.65))]:
        w = us*(us<=end)/(4.*n**2)
        diag = np.sum(w*count)
        actual = np.sum(w*signed)
        total = np.sum(w*count**2)
        sim = np.sum(w*sims,axis=1)/diag
        assert diag>0 and actual<=total+1.e-14
        print(f"{n} z={z:.3f} {name} rows={np.sum((us<=end)&(count>0))} terms={np.sum(count[us<=end])} Q={actual:.8g} diag={diag:.8g} abs={total:.8g} Q/diag={actual/diag:.5f} abs/diag={total/diag:.3f} sim/diag={sim.mean():.5f} SD={sim.std(ddof=1):.5f} L4Q={L**4*actual:.4f}",flush=True)

def check():
    n = 10000
    z = math.exp(.35*math.log(n)**.8)
    mu, rough = sieve(n,z)
    for r in range(1,n+1):
        a, b, c = r, 1, True
        for p in range(2,math.isqrt(r)+1):
            if a%p == 0:
                c &= p>z
                a //= p
                b *= -1
                if a%p == 0:
                    b = 0
                while a%p == 0:
                    a //= p
        if a>1:
            c &= a>z
            b *= -1
        assert (mu[r],rough[r]) == (b*c,c), (r,mu[r],rough[r],b,c,a,z)
    print("Trial division through 10000 passed.")
if __name__ == '__main__':
    check()
    for n in [10000000,20000000,30000000]:
        experiment(n)
