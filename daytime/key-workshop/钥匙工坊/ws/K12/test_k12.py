"""Odd character packet statistics. Run Python -B with OMP_NUM_THREADS=1."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from math import ceil, log


def weights(n):
    prime = np.ones(n, bool)
    prime[:2] = False
    for p in range(2, int(n**.5)+1):
        if prime[p]:
            prime[p*p::p] = False
    w = np.zeros(n)
    w[prime] = np.log(np.flatnonzero(prime))
    lam = w.copy()
    for p in np.flatnonzero(prime):
        t = int(p)**2
        if t >= n:
            break
        while t < n:
            lam[t] = log(p)
            t *= int(p)
    return w, lam


def coordinates(n):
    # CRT coordinates. Each row of odd character FFT is labelled by its
    # exponent at each cyclic factor. Separate its value at -1 by parity.
    from sympy import factorint, primitive_root
    residues, parity, shape = np.array([0]), np.array([0]), []
    for p, e in factorint(n).items():
        q = p**e
        unit = (n//q)*pow(n//q, -1, q)
        residues = (residues + unit) % n
        if q == 2:
            continue
        factors = [(int(primitive_root(q)), q-q//p, 1)] if p != 2 else [(-1,2,1),(5,q//4,0)]
        for g, d, sign in factors:
            if d == 1:
                continue
            mult = np.empty(d, np.int64)
            x = 1
            for i in range(d):
                mult[i] = (1 + (x-1)*unit) % n
                x = x*g % q
            residues = np.outer(residues, mult).ravel() % n
            parity = (parity[:,None] + sign*np.arange(d)).ravel() % 2
            shape.append(d)
    index = np.full(n, -1, np.int64)
    index[residues] = np.arange(residues.size)
    assert np.all(index[residues] == np.arange(residues.size))
    return index, tuple(shape), parity.astype(bool)


def sample(n, w):
    rng = np.random.default_rng(1200+n)
    m = np.arange(1, n//2)
    heads = rng.integers(2, size=m.size)
    out = np.zeros(n)
    out[m] = 2*w[m]*heads
    out[n-m] = 2*w[n-m]*(1-heads)
    return out


def ratio_variance(n, c, left, a, cuts):
    # Never use m=r. Split each cosine between r/m and m/r.
    coeff = np.zeros(n)
    for lo, hi in zip(cuts[:-1], cuts[1:]):
        f = left[lo:hi]
        u = a[lo:hi]*c[f]
        v = a[lo:hi]*c[n-f]
        for i in np.flatnonzero(u):
            for j in np.flatnonzero(v):
                if i == j:
                    continue
                m, r = int(f[i]), int(f[j])
                val = (3/n)*u[i]*v[j]
                coeff[(m*pow(r,-1,n)) % n] += val
                coeff[(r*pow(m,-1,n)) % n] += val
    assert coeff[1] == coeff[-1] == 0
    return .5*np.sum((coeff[1:]-coeff[:0:-1])**2)


def diagonal(n, c, left, a, cuts):
    x = (a*c[left])**2
    y = (a*c[n-left])**2
    return 18/n**2*(sum(x[i:j].sum()*y[i:j].sum() for i,j in zip(cuts,cuts[1:])) - x@y)


def check(n, names, mult=2, verify=False):
    w, lam = weights(n)
    weights_all = dict(P=w, L=lam, U=sample(n, w))
    index, shape, odd = coordinates(n)
    k = ceil(mult*log(n)**2)
    left = np.arange(n//3+1, n//2)
    left = left[(index[left]>=0) & (lam[left]+lam[n-left]>0)]
    t = ((6*left-2*n)*k)
    blocks = t//n
    a = (8/3)**.5*np.sin(np.pi*(t%n)/n)**2
    cuts = np.searchsorted(blocks, np.arange(k+1))
    for name in names:
        c = weights_all[name]
        stat = np.zeros(odd.sum())
        direct = (6/n)*np.sum(a*a*c[left]*c[n-left])
        buf = np.zeros((2,odd.size))
        for lo, hi in zip(cuts[:-1],cuts[1:]):
            m = left[lo:hi]
            if not (np.any(c[m]) and np.any(c[n-m])):
                continue
            buf.fill(0)
            buf[0,index[m]] = a[lo:hi]*c[m]
            buf[1,index[n-m]] = a[lo:hi]*c[n-m]
            x,y = np.fft.fftn(buf.reshape((2,)+shape),axes=tuple(range(1,len(shape)+1))).reshape(2,-1)[:,odd]
            stat -= (x.real*y.real+x.imag*y.imag)*(6/n)
        assert abs(stat.mean()-direct) < 1.e-9
        b = np.mean(stat>=.9)
        v = stat.var()
        if verify:
            assert abs(ratio_variance(n,c,left,a,cuts)-v) < 1.e-9
        d = diagonal(n,c,left,a,cuts)
        yield (n,k,name,b,v,stat.mean(),np.median(stat),int(odd.sum()),d,v-d)


if __name__ == "__main__":
    print("N K type fraction variance mean median #odd diagonal remainder",flush=True)
    for n in [2**15,2**16,2**17,2**18, 2*65537, 120120, 3**10*2]:
        for row in check(n,"LPU",verify=n==32768):
            print(*row,flush=True)
    rows = [row for n in range(32768,32896,2) for row in check(n,"LPU",verify=n<=32772)]
    for name in "LPU":
        sub = [r for r in rows if r[2]==name]
        print(name, len(sub), "passing", sum(int(r[3]>=.6 and r[4]<=.8) for r in sub))
        for i in [3,4,5]:
            print(min((float(r[i]),r[0]) for r in sub), max((float(r[i]),r[0]) for r in sub))
    for mult in [.25,.5,1,2,4]:
        for n in [32768,32836,120120]:
            for row in check(n,"L",mult=mult):
                print(mult,*row[:6])
