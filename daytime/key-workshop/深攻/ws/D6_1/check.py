"""D6_1.  Python -B, no external data. Full ordered reflection."""
import os
os.environ['OMP_NUM_THREADS'] = '1'
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['MKL_NUM_THREADS'] = '1'
import numpy as np
import math


def sieve(n):
    prime = np.ones(n, dtype=bool)
    prime[:2] = False
    for p in range(2, math.isqrt(n)+1):
        if prime[p]:
            prime[p*p::p] = False
    lam = np.zeros(n)
    ps = np.flatnonzero(prime)
    lam[ps] = np.log(ps)
    for p in ps[ps*ps<n]:
        k = p*p
        while k < n:
            lam[k] = lam[p]
            k *= p
    return prime, lam


def singular(n):
    s = 1.320323631693739
    for p in range(3, n+1, 2):
        if n % p == 0:
            s *= (p-1)/(p-2)
            while n % p == 0:
                n //= p
        if n == 1 or n & (n-1) == 0:
            break
    return s


def test(n, lo, u):
    prime, lam = sieve(n)
    logn = math.log(n)
    v = .499-u
    norm = n*singular(n)
    pp = np.flatnonzero(lam)
    cap = int(n**u)
    mu = np.ones(cap+1)
    for p in pp[(pp<=cap) & prime[pp]]:
        mu[p::p] *= -1
        mu[p*p::p*p] = 0
    c = np.zeros(n)
    j = np.zeros(n)
    logs = np.log(np.maximum(1, np.arange(n)))
    for d in range(1, cap+1):
        t = (math.log(d)/logn-lo)/(u-lo)
        w = 1 if t<=0 else 0 if t>=1 else 1/(1+math.exp(min(700,1/(1-t)-1/t)))
        c[d::d] += mu[d]*w
        j[d::d] += mu[d]*w*logs[1:(n-1)//d+1]
    I = j
    for b in pp[pp<=n**v]:
        I[b] += lam[b]
        I[b::b] -= lam[b]*c[1:(n-1)//b+1]
    c[1] -= 1
    f = -c
    T = np.zeros(n)
    A = np.zeros(n)
    B = pp[pp>n**v]
    for a in range(2, (n-1)//B[0]+1):
        if f[a]:
            b = B[:np.searchsorted(B,(n-1)//a,side='right')]
            val = f[a]*lam[b]
            T[a*b] += val
            A[a*b] += np.abs(val)
    err = np.max(np.abs(I+T-lam))
    assert err<1.e-10 and not np.any(T[prime])
    def bracket(x,y):
        return np.sum(x[1:]*y[:0:-1])/norm
    def band(out, i, absolute=False):
        for b in B[(B>n**(v+.001*i)) & (B<=n**(v+.001*(i+1)))]:
            val = f[1:(n-1)//b+1]*lam[b]
            out[b::b] += np.abs(val) if absolute else val
    def corner(absolute):
        cum = np.zeros(n)
        row = np.zeros(n)
        total = 0.
        for i in range(26):
            band(cum, i, absolute)
            row.fill(0.)
            band(row,25-i,absolute)
            total += bracket(cum,row)
        return total
    K, ka = corner(False), corner(True)
    X = bracket(T,T)-K
    G = bracket(lam,lam)
    ii, it = bracket(I,I), bracket(I,T)
    assert abs(G-ii-2*it-K-X)<1.e-10
    rng = np.random.default_rng(n+20261212)
    ps = np.flatnonzero(prime)
    take = np.zeros(n, dtype=bool)
    take[ps] = rng.integers(2,size=len(ps))
    rnd = lam.copy()
    rnd[ps] *= 2*take[ps]
    p = ps[(ps<n//2) & prime[n-ps]]
    take[n-p] = ~take[p]
    take[n//2] = False
    U = lam.copy()
    U[ps] *= 2*take[ps]
    assert bracket(U*prime,U*prime)==0
    assert not np.any(T[(U!=lam) | (rnd!=lam)])
    def obs(src):
        t = src-I
        return (bracket(src*prime,src*prime), bracket(t,t)-K)
    out = [n, u, G, ii, it, K, ka, X, bracket(A,A)-ka,
           *obs(U), *obs(rnd), err]
    print(','.join(str(x) if i<2 else f'{x:.9g}' for i,x in enumerate(out)),flush=True)
    # Semiprime row certificate. All bounds checked by integer powers.
    if u==.005:
        if n==262144:
            rows = [(61,2081,53,2551),(139,659,199,857)]
            for p,a,q,b in rows:
                assert all(prime[j] for j in (p,a,q,b))
                assert p*a+q*b==n
                assert min(p,q)**10>n**3 and max(p,q)**500<n**247
                assert min(a,b)**25>n**13
            assert rows[0][1]>rows[1][1] and rows[0][3]>rows[1][3]
            print('# exact two-row certificate verified',rows)
        big = np.zeros(n, dtype=np.int64)
        for p in ps[(ps>n**.31)&(ps<n**.43)]:
            assert int(p)**100>n**31 and int(p)**100<n**43
            q = np.flatnonzero(prime[n//(4*p)+1:(n-1)//p+1])+n//(4*p)+1
            q = q[q>n**.52]
            big[p*q]=q
        m = np.arange(n//4+1, n//2)
        m = m[(big[m]>0)&(big[n-m]>0)]
        if len(m):
            assert np.allclose(T[m],-np.log(big[m]))
            assert np.allclose(T[n-m],-np.log(big[n-m]))
            a = np.argsort(big[m])
            b = np.argsort(big[n-m])
            x,y = np.log(big[m[a]]),np.log(big[n-m[b]])
            d = np.argmax((x[::-1]-x)*(y[::-1]-y))
            print('# permutation',n,len(m),float(np.sum(x*(y-y[::-1]))/norm),
                  'witness ordered m1 m2 r1 r2',m[a[d]],m[a[-1-d]],n-m[b[d]],n-m[b[-1-d]],
                  'large primes',big[m[a[d]]],big[m[a[-1-d]]],big[n-m[b[d]]],big[n-m[b[-1-d]]],flush=True)


if __name__=='__main__':
    print('N,u,G,II,IT,corner,corner_abs,X,X_abs,Uprime,Ucoherent,randomprime,randomcoherent,max_error')
    for n in (262144,510510,1048576,2097152,3000000):
        for lo,u in ((.003,.005),(.15,.24)):
            test(n,lo,u)
