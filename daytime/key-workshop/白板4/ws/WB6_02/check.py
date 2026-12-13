"""Signed reflection test. Run with D:/anaconda/python.exe -B check.py."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np
import math
import csv
import time

t = math.log(4 / 3)


def primitive(z, h):
    # Second primitive vanishing to first order at h.
    r = t * (z-h)
    return (6*math.exp(-t*h)*(np.expm1(-r)+r)
            - math.exp(-2*t*h)*(np.expm1(-2*r)+2*r))/(t*t)


def sieve(n):
    prime = np.ones(n-1, dtype=bool)
    prime[:2] = False
    mu = np.ones(n-1, dtype=np.int8)
    f = np.ones(n-1)
    g = np.ones(n-1)
    L = math.log(n)
    for p in range(2,n-1):
        if prime[p]:
            prime[2*p::p] = False
            mu[p::p] *= -1
            mu[p*p::p*p] = 0
            v = -t*math.log(p)/L
            f[p::p] *= -math.expm1(v)
            g[p::p] *= -math.expm1(2*v)
    return prime[2:], mu, f[2:]*L/t, g[2:]*L/t


def margin(x, a, h, upper):
    # Ordered product of two divisor marginals. Sum the exponential
    # and linear parts by prefix/suffix, avoiding a quadratic array.
    if upper:
        x,a = x[::-1],a[::-1]
        j = np.searchsorted(-x, x-h)
    else:
        j = np.searchsorted(x,h-x)
    def accum(v):
        return np.r_[0.,np.cumsum(v)][j]
    A,B = accum(a),accum(a*x)
    value = 0.
    for w,k in [(6,t),(-1,2*t)]:
        u = np.exp(-k*x)
        value += w*np.sum(a*(u*accum(a*u) +
                  math.exp(-k*h)*((k*(x-h)-1)*A+k*B)))
    return value/t**2


def shadow_slope():
    # Change the right-hand divisor coefficients by +a at 256, -a at
    # 768. The three vanishing moments keep both endpoint scores fixed.
    n = 65536
    L = math.log(n)
    _,mu,_,_ = sieve(n)
    x = np.log([2,16,64,256])/L
    y = np.exp(-t*x)
    a = np.array([1/np.prod(y[i]-np.delete(y,i)) for i in range(4)])
    a /= max(abs(a))
    moments = np.array([a.sum(),y@a,(y*y)@a])
    assert max(abs(moments)) < 1e-12
    def shift(m):
        r = n-m
        e = np.flatnonzero(r % np.arange(1,r+1) == 0)+1
        z = x[:,None]+np.log(e)/L
        return L**2/(n-3)*a@((primitive(z,1)*(z<1))@mu[e])
    return shift(256)-shift(768)


def test(n):
    L = math.log(n)
    p,mu,f,g = sieve(n)
    M = n-3
    pair = p & p[::-1]
    rng = np.random.default_rng(n)
    w = np.ones(M,dtype=int)
    w[p] = 2*rng.integers(2,size=p.sum())
    left = np.flatnonzero(pair[:M//2])
    w[M-1-left] = 2-w[left]
    if pair[M//2]:
        w[M//2] = 0
    assert not np.any(pair & (w*w[::-1]!=0))
    ww = w*w[::-1]
    # Keep both coefficient arrays on composites. Only the V=0
    # prime rows are multiplied by zero in the second experiment.
    full = 6*f*f[::-1]-g*g[::-1]
    d = np.flatnonzero(mu[1:])+1
    x = np.log(d)/L
    freq = (n-2)//d - (d==1)
    # CSR lists of squarefree divisors, including 1, for each m.
    j0 = np.cumsum(freq)-freq
    ds = np.repeat(d,freq)
    ms = (np.arange(len(ds))-np.repeat(j0,freq)+1+(ds==1))*ds
    start = np.r_[0,np.cumsum(np.bincount(ms,minlength=n-1)[2:])]
    ds = ds[np.argsort(ms,kind="stable")]
    count = np.diff(start)
    logd = np.log(np.arange(1,n))/L
    joint = np.zeros((3,3))
    for i in range(0,M,5000):
        m = np.arange(i,min(i+5000,M))
        r = M-1-m
        num = count[m]*count[r]
        ii = np.repeat(m,num)
        jj = M-1-ii
        pos = np.arange(len(ii))-np.repeat(np.cumsum(num)-num,num)
        b = ds[start[ii]+pos//count[jj]]
        c = ds[start[jj]+pos%count[jj]]
        z = logd[b-1]+logd[c-1]
        signs = mu[b]*mu[c]
        for col, mask, h in [(0,z<1,1.),(1,z>1.5,1.5),(2,z>=0,0.)]:
            vals = signs[mask]*primitive(z[mask],h)
            joint[0,col] += vals.sum()
            joint[1,col] += vals[~pair[ii[mask]]].sum()
            joint[2,col] += (vals*ww[ii[mask]]).sum()
    output = []
    for v,keep in enumerate([np.ones(M,dtype=int),(~pair).astype(int),w]):
        freq2 = freq.copy()
        freq2[0] += keep.sum()-M
        freq2[1:] += keep[d[1:]-2]-1
        a = mu[d]*freq2.astype(float)
        low = L**2*(joint[v,0]-margin(x,a,1.,False)/M)/M
        high = L**2*(joint[v,1]-margin(x,a,1.5,True)/M)/M
        base = 6*((f*keep).sum()/M)**2-((g*keep).sum()/M)**2
        total = (full*keep*keep[::-1]).sum()/M
        err = abs(total-L**2*joint[v,2]/M)
        assert err < 1e-8
        mid = total-base-low-high
        output.append([n, ["P","V0","Urand"][v],int(pair.sum()),base,low,mid,high,total,err])
    return output


if __name__ == "__main__":
    starttime = time.time()
    print("Composite perturbation, low-band slope:",shadow_slope())
    cases = sorted(set([10000,16384,30030,65536,100000,131072,200000,240240,262144]
                       + list(range(10002,10042,2))))
    holdout = list(range(50000,50064,2)) + [524286,524288,524290]
    with open("test.csv","w",encoding="utf-8",newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["N","model","ordered_PP","base","low","middle","high","score","abs_error"])
        for n in cases + holdout:
            for row in test(n):
                writer.writerow(row)
                print(*row[:3],*(round(v,6) for v in row[3:]),flush=True)
    print("seconds",time.time()-starttime)
