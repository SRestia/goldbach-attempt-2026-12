"""Finite checks for RK10. Run with python -B audit.py. Outputs to stdout only."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
from math import exp, log, isqrt, fsum
import numpy as np

H = 1/64


def f(t):
    s = (.5-t)/H - 1
    if s <= 0:
        return 0.
    if s >= 1:
        return .5-t
    return (.5-t)/(1+exp(min(700.,1/s-1/(1-s))))


def audit(n):
    L = log(n)
    z = exp(.35*L**.8)
    prime = np.ones(n+1, bool)
    prime[:2] = False
    sp = np.zeros(n+1, np.int32)
    for p in range(2,isqrt(n)+1):
        if prime[p]:
            prime[p*p::p] = False
            sp[p*p::p] = p  # any prime divisor works
    ps = np.flatnonzero(prime)
    odd = ps[1:]
    M = n/L*np.prod(1.-1./(odd-1.)**2)*np.prod((odd[n%odd==0]-1.)/(odd[n%odd==0]-2.))
    rng = np.random.default_rng(n)
    chi = np.zeros(n+1, np.int8)
    chi[ps] = rng.choice([-1,1],len(ps))
    m = ps[ps < n//2]
    paired = m[prime[n-m]]
    chi[n-paired] = -chi[paired]
    chi[n//2] = -1
    iid = rng.choice([0,2],len(m))
    B = np.zeros((6, n.bit_length()))
    O = C = E = P = mass = 0.
    old = old_rough = 0
    stars = []
    err = 0.
    flips = 0
    for i, a in enumerate(m):
        p = int(a)
        r = n-p
        t = r
        fac = []
        while t>1:
            v = int(sp[t]) or t
            fac.append(v)
            t //= v
        window = 8*n < 22*p < 9*n and 13*n < 22*r < 14*n
        if window and any(r%k==0 and prime[r//k] for k in [15,21,33,39,51,57]):
            old += 1
            old_rough += min(fac)>z
        if min(fac)<=z or len(set(fac))!=len(fac):
            continue
        mu = (-1)**len(fac)
        ch = 1
        div = [(1,1)]
        for v in fac:
            ch *= int(chi[v])
            div += [(d*v,-u) for d,u in div]
        lp = log(p)
        lr = log(r)
        hh = gg = 0.
        q = max(fac)
        k = r//q
        eligible = mu==-1 and k>1 and k**32<r**15
        flips += eligible
        if eligible and window and not prime[n-q] and q*q>n:
            stars.append((p,q,k))
        row = np.array([mu,(1+chi[p])*mu,(1+chi[p])*(1-(1+ch)*(1-mu)),
                        iid[i]*mu,mu+2*eligible,1.])*lp
        for d,u in div:
            x = log(d)/lr
            fd = f(x)
            hh += u*fd
            gg += u*(.5-x-fd+f(1-x))
            mass += lp*fd
            if fd:
                B[:,d.bit_length()-1] += row*(u*fd)
        err = max(err,abs((1-mu)*hh+gg-int(prime[r])))
        if eligible:
            assert abs(hh)+abs(gg)<1.e-12
        O += lp*hh
        C += lp*gg
        E += lp*abs(gg)
        P += lp*prime[r]
    assert abs(O+C-B[0].sum()-P)<1.e-8*M
    assert abs(B[0].sum()-B[4].sum())<1.e-8*M
    assert abs(B[5].sum()-O)<1.e-8*M
    assert all(chi[p]+chi[n-p]==0 for p in paired)
    leaves = {p for p,q,k in stars}
    centers = {q for p,q,k in stars}
    assert len(leaves)==len(stars) and not leaves & centers
    assert all(n%q and not prime[n-q] for q in centers)
    # Cross term for the two choices of sign: same-star center in r.
    # The model here resets small primes and uses chi(v)=1 for small factors.
    sid = {p:q for p,q,k in stars}
    sid.update({q:q for q in centers})
    same = set()
    for p in sid:
        r = n-p
        for v in (sid[p],):
            if r%v==0:
                same.add((p,v,r//v))
        # A leaf cannot divide the reverse complement unless it equals it
        # or occurs twice. Check both integer cases explicitly.
        for j in (1,2):
            if r%j==0 and r//j in leaves:
                assert sid[r//j]!=sid[p]
    assert same==set(stars)
    print(f"N={n} z={z:.4f} old={old}/{old_rough} new={len(stars)} centers={len(centers)}"
          f" sumlogp/M={fsum(log(p) for p,q,k in stars)/M:.6f} flips={flips}")
    print("O,C,E,P,mass /M", np.round(np.array([O,C,E,P,mass])/M,6), "err",err)
    for name,b in zip(['true','leftU','bothU','iidLeft','flip','rightSelberg'],B/M):
        print(name, "B0, sum, D",*(f"{v:.6f}" for v in [b[0],b.sum(),abs(b).sum()]))


if __name__ == '__main__':
    for n in (2_000_002,4_000_000,16_000_000):
        audit(n)
