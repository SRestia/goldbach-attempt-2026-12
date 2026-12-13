"""Floating diagnostics for two dispersions of p+m*q=N, m>1.
Usage: python -B round2_dilates.py 12 26 round2_dilates.jsonl
Only creates a fresh JSONL file. One thread, no compiler cache.
"""
import math, random, sys, time, json
import numpy as np
from numba import njit
from scipy.special import expi


def primes(x):
    # Entry i denotes 2*i+1. We never need 2.
    ok = np.ones((x+1)//2, np.bool_)
    ok[0] = False
    for p in range(3, math.isqrt(x)+1, 2):
        if ok[p//2]:
            ok[p*p//2::p] = False
    ps = np.nonzero(ok)[0].astype(np.int32)*2+1
    return ps


@njit(cache=False)
def factors(ps, limit, z, y0):
    size = (limit+1)//2
    ratio = np.ones(size, np.float64)
    counts = np.zeros(size, np.int32)
    small = np.zeros(size, np.int32)
    big = np.zeros(size, np.int32)
    for pp in ps:
        p = np.int64(pp)
        if p > limit:
            break
        for i in range(p//2,size,p):
            ratio[i] *= (p-1)/(p-2)
            counts[i] += (3 if p < z else 1)
            small[i] += int(p < y0)
            big[i] = p
        for i in range((p*p)//2,size,p*p):
            counts[i] += 3
    ids = np.nonzero((counts>=1)&(counts<=2)&(small<2))[0]
    return ratio, 2*ids+1, 1.-.5*small[ids], big[ids], counts[ids]


@njit(cache=False)
def counts_all(n, ps, theta, zodd, y0, limit):
    size = (limit+1)//2
    c = np.zeros(size,np.float64)
    for qq in ps:
        q = np.int64(qq)
        if q < y0:
            continue
        last = (n-3)//q
        if last < zodd:
            break
        assert last <= limit
        pos = (n-zodd*q)//2
        for i in range(zodd//2,(last+1)//2):
            c[i] += theta[pos]
            pos -= q
    return c


@njit(cache=False)
def counts_max(n, ps, theta, ms, lower):
    out = np.zeros(ms.size,np.float64)
    for i in range(ms.size):
        m = ms[i]
        a = np.searchsorted(ps, math.ceil(lower[i]))
        b = np.searchsorted(ps, (n-3)//m+1)
        for t in range(a,b):
            out[i] += theta[(n-m*np.int64(ps[t]))//2]
    return out


def verify_small(n, ps, theta, z, y0, all_actual, t2, t3):
    pset = {int(p) for p in ps if p < n}
    for m in range(z|1,(n-3)//y0+1,2):
        c = sum(math.log(n-m*q) for q in pset if q>=y0 and n-m*q in pset)
        assert abs(all_actual[m//2]-c) < 1e-8
    totals = [0.]*4
    for p in pset:
        a, fac = n-p, []
        d = 3
        while d*d <= a:
            while a%d==0:
                fac.append(d)
                a //= d
            d += 2
        if a>1:
            fac.append(a)
        if len(fac) not in (2,3) or min(fac)<z or len(set(fac))!=len(fac):
            continue
        totals[len(fac)] += math.log(p)*max(0.,1-.5*sum(q<y0 for q in fac))
    assert abs(t2-totals[2])+abs(t3-totals[3]) < 1e-8


def singular(n):
    # First million odd denominators suffice for floating diagnostics.
    s = twin
    t = n
    while t%2==0:
        t //= 2
    p = 3
    while p*p<=t:
        if t%p==0:
            s *= (p-1)/(p-2)
            while t%p==0:
                t //= p
        p += 2
    if t>1:
        s *= (t-1)/(t-2)
    return s


def sample(k):
    x = 1 << k
    n0 = x//2
    step = 2
    for p in (3,5,7,11,13,17,19,23,29,31):
        if step*p>n0:
            break
        step *= p
    ns = [x,x-2,n0+2,3*x//4,x//step*step]
    rng = random.Random(137770000+k)
    ns = list(dict.fromkeys(ns))
    while len(ns)<12:
        n = 2*rng.randrange(x//4+1,x//2+1)
        if n not in ns:
            ns.append(n)
    return ns


def run(k):
    x = 1 << k
    z, y0 = 2,2
    while z**10<x:
        z+=1
    while y0**100<x**23:
        y0+=1
    y = x**.23
    ps = primes(x)
    theta = np.zeros(x//2,np.float64)
    theta[ps//2] = np.log(ps.astype(np.float64))
    limit = math.ceil(x/y)+1
    ratio, m0, c0, big, j0 = factors(ps,limit,z,y0)
    h0 = np.maximum(y,big+.5)
    for n in sample(k):
        s = singular(n)
        L = math.log(n)
        scale = s*n/L
        a = counts_all(n,ps,theta,z|1,y0,limit)
        m = np.arange(z|1,int(n/y)+1,2,dtype=np.int64)
        pred = s*ratio[m//2]*(np.gcd(n,m)==1)*np.maximum(0.,expi(np.log(n/m))-expi(math.log(y)))
        full = np.dot(m,(a[m//2]-pred)**2)
        poisson = L*np.dot(m,pred)
        active = m0*h0<=n
        ms,c,h,j = m0[active],c0[active],h0[active],j0[active]
        actual = counts_max(n,ps,theta,ms,h)
        expected = s*ratio[ms//2]*(np.gcd(n,ms)==1)*np.maximum(0.,expi(np.log(n/ms))-expi(np.log(h)))
        u = np.minimum(1.,ms/math.sqrt(x))
        diff = actual-expected
        A = np.sum(c/u)
        var = np.dot(c*u,diff**2)
        ref = L*np.dot(c*u,expected)
        t2 = np.dot(c*(j==2-1),actual)
        t3 = np.dot(c*(j==3-1),actual)
        if k<=14:
            verify_small(n,ps,theta,z,y0,a,t2,t3)
        dstar = float(A*var/scale**2)
        linear = float(np.dot(c,diff)/scale)
        assert dstar>=linear**2-1e-10
        yield dict(k=k,n=n,S=s,full=float(full*(L/n)**2),
                   full_over_ref=float(full/poisson),active=len(ms),
                   star=dstar,star_over_ref=float(var/ref),
                   linear=linear,t2=float(t2/scale),t3=float(t3/scale),
                   baseline=float(np.dot(c,expected)/scale))


if __name__=='__main__':
    t0 = time.perf_counter()
    k1,k2 = map(int,sys.argv[1:3])
    assert 12<=k1<=k2<=26
    pp = primes(10**6).astype(np.float64)
    twin = 2*np.prod(1.-1./(pp-1.)**2)
    with open(sys.argv[3],"x",encoding="utf8") as f:
        for k in range(k1,k2+1):
            rows = list(run(k))
            for row in rows:
                print(json.dumps(row),file=f)
            f.flush()
            print(k,max(r["full"] for r in rows),max(r["star"] for r in rows),
                  sum(r["star"]>.16 for r in rows),round(time.perf_counter()-t0,2),flush=True)
