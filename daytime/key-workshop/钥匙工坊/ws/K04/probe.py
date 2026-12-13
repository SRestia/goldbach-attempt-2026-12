"""K04. Run with OMP_NUM_THREADS=1, python -B probe.py."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from itertools import combinations


def layers(X, t=0.53):
    sieve = np.ones(X + 1, dtype=bool)
    sieve[:2] = False
    for p in range(2, int(X**0.5) + 1):
        if sieve[p]:
            sieve[p*p::p] = False
    primes = np.flatnonzero(sieve)
    band = primes[(primes > X**0.12) & (primes <= X**0.28)]
    h = (1.0/band).sum()
    f = np.zeros(X + 1)
    f[primes] = np.log(primes)
    v = [f]
    for j in range(1, 4):
        g = np.zeros_like(f)
        for r in band:
            g[::r] += v[-1][:X//r+1]
        v.append(g*(t/(h*j)))
    print('X', X, 'band', band.tolist(), 'H', h, flush=True)
    return v, band


def coefficients(v):
    X = len(v[0]) - 1
    size = 2**(2*X-1).bit_length()
    def transform(x):
        return np.fft.rfft(x, size)
    def extract(x):
        return np.fft.irfft(x, size)[:X+1].copy()
    f = transform(sum(v))
    z = extract(f*f)
    g = transform(v[1]+2*v[2]+3*v[3])
    m = extract(f*g)
    del f
    c = extract(g*g)
    del g
    h = transform(2*v[2]+6*v[3])
    d = extract(h*h)
    return z, m, c, d


def moments(v, band):
    X = len(v[0])-1
    vals = tuple(a[X//2+2:X+1:2].copy() for a in coefficients(v))
    for k in range(1,5):
        for s in combinations(band,k):
            d = int(np.prod(s))
            if d > X//2:
                continue
            # odd d, so n/d must be even
            i = X//(4*d)+1
            start = i*d - X//4 - 1
            for a,b in zip(vals, coefficients([f[::d] for f in v])):
                a[start::d] += (-1)**k * b[2*i::2]
    return vals


def stats(tag, data, cut):
    z, m, c, d = data
    assert min(z.min(), m.min(), c.min()) > 0
    x, y, rho = c/m, d/c, z*c/m**2
    b,h,r = cut
    ok = (x <= b) & (y <= h) & (rho >= r)
    print(tag, 'pass', int(ok.sum()), '/', len(ok), 'composite pass', int(((x<=b)&(y<=h)).sum()))
    for a, bound, s in [(x,b,1),(y,h,1),(rho,r,-1)]:
        j = np.argmax(s*a)
        print('bad', int((s*(a-bound)>0).sum()), 'median', np.median(a),
              'worst', a[j], 'at', 2*len(ok)+2+2*j)
    print('worst rho for composite pass', np.min(rho[(x<=b)&(y<=h)], initial=np.inf), flush=True)


if __name__ == '__main__':
    for t,cut in ((.53,(.62,.60,.94)),(.45,(.54,.50,.84))):
        for k in ((18,20,22) if t == .53 else (18,20,22,23,24)):
            v, band = layers(2**k,t)
            if t == .53:
                band = []
            data = moments(v,band)
            stats('true', data,cut)
            if k >= 23:
                z,m,c,d = data
                idx = np.flatnonzero(z*c < cut[2]*m*m)
                print('first failures', 2**(k-1)+2+2*idx[:8], flush=True)
                for i in np.unique(np.r_[idx[:2], np.argmin(z*c/m**2)]):
                    n = 2**(k-1)+2+2*int(i)
                    a = np.arange(1,n)
                    for r in band:
                        if n%r == 0:
                            a = a[a%r != 0]
                    f = sum(v)
                    g = v[1]+2*v[2]+3*v[3]
                    h = 2*v[2]+6*v[3]
                    raw = np.array([(l[a]*r[n-a]).sum() for l,r in ((f,f),(f,g),(g,g),(h,h))])
                    print('direct',n,raw[0]*raw[2]/raw[1]**2,'relative error',
                          np.max(abs(raw/np.array([arr[i] for arr in data])-1)),flush=True)
                    del a,f,g,h
                del z,m,c,d
            if k == 20:
                zero = np.zeros_like(v[0])
                odd = moments([zero,v[1],zero,v[3]],band)
                even = moments([v[0],zero,v[2],zero],band)
                stats('1+lambda (both sides)', odd,cut)
                stats('1-lambda*lambda', tuple(a-b-c for a,b,c in zip(data, odd, even)),cut)
            del v, data
