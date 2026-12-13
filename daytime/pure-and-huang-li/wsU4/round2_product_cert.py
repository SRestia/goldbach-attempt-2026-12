"""Integer check of the P2/P3 inequalities. Independent of the FFT diagnostic.

python -B round2_product_cert.py 14 24 round2_product_cert.jsonl
Single thread, two exact NTTs and CRT, integer error bounds on logarithms.
No existing output file is overwritten. All input arithmetic is generated.
"""
import os
os.environ['TEMP'] = os.environ['TMP'] = os.getcwd()
for key in ('NUMBA_NUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ[key] = '1'
import math
import sys
import json
import time
import numpy as np
from numba import njit
from round2_certify import make_logs, Q

MODS = ((469762049, 3), (2013265921, 31))
Z = 10**16


def check_mod(p, g):
    assert all(p%i for i in range(2,math.isqrt(p)+1))
    m = p-1
    assert pow(g,m,p) == 1
    for i in (2,3,5,7):
        if m%i == 0:
            assert pow(g,(p-1)//i,p) != 1
            while m%i == 0:
                m //= i
    assert m == 1


def build_ntt(p, gen):
    @njit(cache=False)
    def power(x, a):
        res = np.int64(1)
        while a:
            if a&1:
                res = res*x % p
            x = x*x % p
            a >>= 1
        return res

    @njit(cache=False)
    def run(a, inverse):
        n = len(a)
        # Forward decimation in frequency, inverse decimation in time.
        width = 2 if inverse else n
        while 2 <= width <= n:
            half = width//2
            e = (p-1)//width
            w = power(np.int64(gen), p-1-e if inverse else e)
            for off in range(0,n,width):
                r = np.int64(1)
                for j in range(off,off+half):
                    u = np.int64(a[j])
                    v = np.int64(a[j+half])
                    if inverse:
                        v = v*r % p
                    t = u+v
                    if t >= p:
                        t -= p
                    a[j] = t
                    t = u-v
                    if t < 0:
                        t += p
                    if not inverse:
                        t = t*r % p
                    a[j+half] = t
                    r = r*w % p
            if inverse:
                width *= 2
            else:
                width //= 2
        if inverse:
            u = power(np.int64(n), p-2)
            for i in range(n):
                a[i] = u*np.int64(a[i]) % p

    @njit(cache=False)
    def multiply(a, b):
        for i in range(len(a)):
            a[i] = np.int64(a[i])*np.int64(b[i]) % p
    return run, multiply


def test(ntt):
    for (p, g), (run, multiply) in zip(MODS,ntt):
        check_mod(p,g)
        rng = np.random.default_rng(g)
        a = rng.integers(0,p,size=256,dtype=np.int32)
        b = rng.integers(0,p,size=256,dtype=np.int32)
        aa, bb = list(map(int,a)), list(map(int,b))
        run(a,False)
        run(b,False)
        multiply(a,b)
        run(a,True)
        assert all(int(a[t]) == sum(aa[i]*bb[t-i] for i in range(256))%p
                   for t in range(256))


def primes_to(x):
    flags = np.ones(x+1,dtype=np.bool_)
    flags[:2] = False
    for p in range(2,math.isqrt(x)+1):
        if flags[p]:
            flags[p*p::p] = False
    return np.flatnonzero(flags).astype(np.int32)


def twin_constant():
    low, high = 2*Z,2*Z
    b = 100000
    for p0 in primes_to(b)[1:]:
        p = int(p0)
        den = (p-1)**2
        low = low*(den-1)//den
        high = (high*(den-1)+den-1)//den
    # Product over all integers m>=b of 1-1/m^2 equals (b-1)/b.
    return low*(b-1)//b, high


@njit(cache=False)
def labels(x, ps, z):
    kind = np.zeros(x//2, dtype=np.uint8)
    # For all even N in the block, L/R is prod_{p|N,p>2} (p-1)/(p-2).
    left = np.ones(x//4,dtype=np.int32)
    right = np.ones(x//4,dtype=np.int32)
    for p0 in ps:
        p = np.int64(p0)
        if p < z:
            for i in range(p//2, x//2, p):
                kind[i] = 20
        else:
            for i in range(p//2, x//2, p):
                kind[i] += 1
            for i in range((p*p)//2,x//2,p*p):
                kind[i] = 20
        for m in range((x//4//p+1)*p,x//2+1,p):
            left[m-x//4-1] *= p-1
            right[m-x//4-1] *= p-2
    return kind, left, right


@njit(cache=False)
def recover(r1, r2, p, q, inv):
    ans = np.zeros(len(r1),dtype=np.int64)
    for i in range(len(r1)):
        a = np.int64(r1[i])
        b = np.int64(r2[i])
        ans[i] = a+p*((((b-a)%q)*inv)%q)
    return ans


def solve(k, ntt, tc):
    x = 1 << k
    z = 2
    while z**13 < x*x:
        z += 1
    ps = primes_to(x)[1:]
    l = make_logs(x)
    kind, left, right = labels(x,ps,z)
    p, q = MODS[0][0], MODS[1][0]
    assert (p-1)%x == (q-1)%x == 0 and x*17*Q < p*q
    mods = []
    for run, multiply in ntt:
        g = np.zeros(x,dtype=np.int32)
        g[ps//2] = l[ps]
        run(g,False)
        for j in (2,3):
            h = np.zeros(x,dtype=np.int32)
            h[:x//2] = kind == j
            run(h,False)
            multiply(h,g)
            run(h,True)
            mods.append(h[x//4:x//2].copy())
            del h
        del g
    ans = dict(k=k, count=x//4, zceil=z)
    for i in (0,1):
        y = recover(mods[i],mods[i+2],p,q,pow(p,-1,q))
        assert int(y.max()) < x*17*Q
        if k <= 16:
            for ii in (0,1,75,190,len(y)//2,len(y)-1):
                n = x//2+2*ii+2
                assert int(y[ii]) == sum(int(l[w]) for w in ps
                    if w < n and kind[(n-int(w))//2] == i+2)
        lim = 180 if i==0 else 88
        low = high = fail = unknown = 0
        worst = 0
        # Bound rounding by one tick per possible contributing prime.
        primes = len(ps)
        for j, y0 in enumerate(y):
            n = x//2+2*(j+1)
            a = int(l[n])
            c0 = max(0,int(y0)-primes)*(a-1)*int(right[j])*Z
            c1 = (int(y0)+primes)*(a+1)*int(right[j])*Z
            d0 = tc[1]*int(left[j])*Q*Q*n
            d1 = tc[0]*int(left[j])*Q*Q*n
            if c0*100 > lim*d0:
                fail += 1
            elif c1*100 > lim*d1:
                unknown += 1
            low = max(low, c0*10**6//d0)
            t = (c1*10**6+d1-1)//d1
            if t > high:
                high = t
                worst = n
        ans["P"+str(i+2)] = dict(low=low, high=high, n_upper=worst,
                                   fail=fail, unknown=unknown)
    return ans


if __name__ == '__main__':
    k0,k1 = map(int,sys.argv[1:3])
    assert 12 <= k0 <= k1 <= 24
    ntt = [build_ntt(p,g) for p,g in MODS]
    test(ntt)
    tc = twin_constant()
    print('Twin constant enclosure, units 1e-16',tc,flush=True)
    output = open(sys.argv[3],'x',encoding="ascii") if len(sys.argv)>3 else None
    for k in range(k0,k1+1):
        start = time.perf_counter()
        row = solve(k,ntt,tc)
        row["seconds"] = round(time.perf_counter()-start,3)
        msg = json.dumps(row)
        if output is not None:
            print(msg, file=output, flush=True)
        print(msg,flush=True)
    if output is not None:
        output.close()
