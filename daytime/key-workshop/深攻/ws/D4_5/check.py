"""Direct checks. Run D:/anaconda/python.exe -B check.py"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np
from math import log, exp, isqrt


def rho(x):
    y = np.clip(x, 0.001, 0.999)
    return 1/(1+np.exp(np.clip(1/y-1/(1-y), -700, 700))) * (x>0)*(x<1) + (x>=1)


def run(n, h=1/32):
    L = log(n)
    z = exp(.35*L**.8)
    k = n//2
    rng = np.random.default_rng(n)
    prime = np.ones(n+1, bool)
    prime[:2] = False
    for d in range(2, isqrt(n)+1):
        if prime[d]:
            prime[d*d::d] = False
    primes = np.flatnonzero(prime)
    mu = np.ones(n+1, np.int8)
    mu[0] = 0
    rough = np.ones(n+1, bool)
    la = np.zeros(k)
    w = np.zeros(k)
    p = primes[primes<k]
    w[p] = np.log(p)
    la[:] = w
    for d in primes:
        mu[d::d] *= -1
        if d <= z:
            rough[d::d] = False
        j = d*d
        if j <= n:
            mu[j::j] = 0
        while j < k:
            la[j] = log(d)
            j *= d
    r = n-np.arange(k)
    ok = rough[r] & (mu[r]!=0)
    H = np.zeros(k)
    G = np.zeros(k)
    for d in range(1, isqrt(n)+1):
        if mu[d]==0 or not rough[d]:
            continue
        ix = np.arange(n%d, min(k, n-d*d+1), d)
        ix = ix[ok[ix]]
        t = .5-log(d)/np.log(r[ix])
        f = t*rho(t/h-1)
        H[ix] += mu[d]*f
        G[ix] += mu[d]*(t-f)*(1-mu[r[ix]])
    F = H*mu[r]
    A = H+G
    assert np.max(abs(A-F-prime[r])) < 1.e-12
    P = w@prime[r]
    Sng = 2*.6601618158468696
    for d in primes[1:]:
        if n%d==0:
            Sng *= (d-1)/(d-2)
    M = Sng*n/(2*L)
    diag = prime[k]*log(k)
    print(f'N={n} z={z:.3f} M={M:.1f} P/M={P/M:.6f} diag={diag:.3f}')
    for u in (h/4, .18):
        v = int(n**u)
        c = np.zeros(k)
        I = np.zeros(k)
        for d in range(1,v+1):
            a = mu[d]*(1-float(rho(2*log(d)/(u*L)-1)))
            if not a:
                continue
            c[d::d] -= a
            I[d::d] += a*np.log(np.arange(1,(k-1)//d+1))
            for e in np.flatnonzero(la[:v+1]):
                I[d*e::d*e] -= a*la[e]
        c[1] = 0
        I[:v+1] += la[:v+1]
        bs = np.flatnonzero(la[:k//2+1])
        bs = bs[bs>v]
        D = np.zeros(k)
        for b in bs:
            D[2*b::b] += la[b]*c[2:(k-1)//b+1]
        assert np.max(abs(I+D-la)) < 1.e-11

        def measure(F0, A0=A, source=w, target=prime[r], center=diag, graph=False):
            T = source@A0 - I@F0 - (source-la)@F0 + center
            S = D@F0
            assert abs(T-S-source@target-center)<1.e-6
            B = 0.
            anchor = 0.
            if graph:
                owner = np.full(k, -1, np.int32)
                parent = {}
                sums = {}
                def root(x):
                    while parent[x] != x:
                        parent[x] = parent[parent[x]]
                        x = parent[x]
                    return x
            for b in bs:
                x = F0[2*b::b]
                start = max(0, int(n**(u/2))-1)
                if start >= len(x):
                    continue
                j = start+np.argmax(abs(x[start:]))
                if not x[j]:
                    continue
                y = c[2:len(x)+2]
                B += la[b]*abs(y@x)
                if graph:
                    a = np.flatnonzero(x)+2
                    m = b*a[a>n**(u/2)]
                    if not len(m):
                        continue
                    parent[b] = b
                    sums[b] = la[b]*(y@x)
                    old = owner[m]
                    for other in old[old>=0]:
                        parent[root(other)] = b
                    owner[m] = b
                products = x*x[j]
                products[j] = 0
                anchor += la[b]*(y[j]*x[j]+(y@products)/x[j])
            assert abs(anchor-S)<1.e-6
            if graph:
                agg = {}
                for b, value in sums.items():
                    j = root(b)
                    agg[j] = agg.get(j, 0.)+value
                norm = sum(abs(v) for v in agg.values())
                assert abs(S)-1.e-6 <= norm <= B+1.e-6
                print(f'  graph columns={len(sums)} components={len(agg)} norm/M={norm/M:.6f}')
            return np.array([T,S,T-S,B,abs(D)@abs(F0)])/M

        base = measure(F, graph=True)
        print(f' u={u:.6f} V={v} T,S,margin,B,mass / M', *(f'{x:.6f}' for x in base))
        # Finite shadow. Preserve the log m sum on selected m=pq.
        ix = []
        cols = []
        for d in primes[(primes>v)&(primes<n**.32)]:
            q = primes[(primes>isqrt(n)) & (primes<=(k-1)//d)]
            q = q[(mu[n-d*q]==1)&(H[d*q]>.04)]
            ix.extend(d*q)
            cols.extend(q)
        ix = np.array(ix, int)
        q, inv = np.unique(cols, return_inverse=True)
        weight = np.bincount(inv, H[ix]*np.log(ix))
        order = rng.permutation(len(q))
        cut = weight.sum()/2
        val = np.clip((cut-np.cumsum(weight[order])+weight[order])/weight[order],0,1)
        shift = np.zeros(k)
        shift[ix] = H[ix]*(2*val[np.argsort(order)][inv]-1)
        assert abs(shift@I)<1.e-6
        best = max([measure(F+t*shift,A+t*shift) for t in (-1,1)],key=lambda x:x[3])
        print(f' shadow cells={len(ix)} B/M={best[3]:.6f} S drift={best[1]-base[1]:.2e}')
        if u==h/4:
            # V on the right only, U and independent half on both sides.
            for name in ('V','U','half'):
                left = np.ones(k)
                right = np.ones(k)
                gp = p[prime[n-p]]
                cen = diag
                if name=='V':
                    right[gp] = 0
                    cen = 0
                else:
                    left[p] = 2*rng.integers(2,size=len(p))
                    mask = prime[r]
                    right[mask] = 2*rng.integers(2,size=mask.sum())
                    if name=='U':
                        right[gp] = 2-left[gp]
                        cen = 0
                    else:
                        cen *= 4*rng.integers(2)*rng.integers(2)
                y = measure(F+(1-right)*prime[r], A, left*w, right*prime[r], cen)
                print(name, *(f'{x:.6f}' for x in y[:4]))


for N in (200000, 1000000, 2000002, 2000006, 4000000):
    run(N)
