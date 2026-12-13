"""WB4_02. All upper certificates use integer arithmetic after counting."""
import os
for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[name] = "1"
from math import isqrt
from functools import lru_cache
import numpy as np

S = 1 << 60


def ceildiv(a, b):
    return -((-a) // b)


@lru_cache(None)
def cos_bounds(k):
    """Enclose S*cos(i*pi/k), i=0,...,k. k a power of two."""
    if k == 1:
        return [(S, S), (-S, -S)]
    out = [(0, 0)] * (k + 1)
    for j, (l, h) in enumerate(cos_bounds(k//2)):
        x = isqrt((S+l)*S//2)
        y = min(S, isqrt((S+h)*S//2)+1)
        out[j] = x, y
        out[k-j] = -y, -x
    out[0], out[k//2], out[k] = (S,S), (0,0), (-S,-S)
    return out


def atanh2(l, h):
    """Lower bound, scaled by S, on 2*atanh(l/h) for 0<=l/h<=1/3."""
    w = l*S//h
    term = w
    total = 0
    for j in range(1, 34, 2):
        total += (2*term)//j
        term = term*w*w//(S*S)
    return total


LN2 = atanh2(1, 3)


def neglog(x):
    """Lower bound on -S*log(x/S), 0<x<=S."""
    j = max(0, S.bit_length()-x.bit_length()-1)
    y = x << j
    return j*LN2 + atanh2(S-y, S+y)


def cert(c, k, lower=False):
    # c[j] is the count with D=j. Only the mean and differences enter.
    m = sum(c)
    first = sum(j*v for j, v in enumerate(c))
    varnum = m*sum(j*j*v for j, v in enumerate(c)) - first**2
    div = (lambda a,b: a//b) if lower else ceildiv
    a = div(S*(first-2*m), m)
    corr = [sum(v*w for v,w in zip(c,c[h:])) for h in range(len(c))]
    tab = cos_bounds(k)
    trig = [pair[0 if lower else 1] for pair in tab + tab[-2:0:-1]]
    err = ceildiv(S*10*varnum, 4*k*k*m*m)
    def node(i):
        v = sum(b*trig[i*h % (2*k)] for h,b in enumerate(corr))
        return div(2*v-S*corr[0], m*m)
    prev = node(0)
    sums = [0]*4
    for i in range(1,k+1):
        now = node(i)
        if lower:
            f = min(prev,now)-err
            u = S-tab[i-1][1]
            if f>0 and u>0:
                # Simpler upper on -log using 2*y/(1-y^2) >= 2*atanh(y).
                j = max(0,S.bit_length()-f.bit_length()-1)
                y = f << j
                logup = j*ceildiv(3*S,4) + ceildiv(S*S-y*y, 2*y)
                sums[4*(i-1)//k] += max(0, a-ceildiv(logup*S,2*u)-ceildiv(3*(2*S-u),4))
        else:
            f = min(S, max(prev,now)+err)
            u = S-tab[i][0]
            sums[4*(i-1)//k] += max(0, a-neglog(f)*S//(2*u)-3*(2*S-u)//4)
        prev = now
    return [div(t*10**6, S*k) for t in sums]


def midpoint(c, k=16384):
    # Exploratory, no rounding guarantee.
    t = (np.arange(k)+0.5)*np.pi/k
    u = 2*np.sin(t/2)**2
    f = np.abs(np.polynomial.polynomial.polyval(np.exp(1j*t),np.array(c)/sum(c)))
    a = np.average(np.arange(len(c)),weights=c)-2
    return np.maximum(0,a+np.log(f)/u-.75*(2-u)).mean()


def omega(n):
    v = np.zeros(n+1, dtype=np.int8)
    for p in range(2,n+1):
        if v[p] == 0:
            j = p
            while j <= n:
                v[j::j] += 1
                j *= p
    return v


def counts(n, v):
    x = np.arange(3,n-1,2)
    x = x[np.gcd(x,n)==1]
    return np.bincount(v[x]+v[n-x]).tolist()


if __name__ == "__main__":
    sample = [500, 1000, 2000, 5000, 10000, 30030, 50000, 100000, 100002,
              100004, 200000, 500000, 1000000, 1000002, 1000004, 2000000,
              5000000, 10000000]
    v = omega(max(sample))
    print("n M pairs 4 quarter upper bounds (millionths) total  midpoint: real V0 V2  V0 V2 lower (millionths)")
    for n in sample:
        c = counts(n,v)
        q = cert(c, 2048)
        b = [midpoint(c[:2]+[i*c[2]]+c[3:]) for i in (1,0,2)]
        low = [sum(cert(c[:2]+[i*c[2]]+c[3:],2048,True)) for i in (0,2)]
        print(n, sum(c), c[2], *q, sum(q), *(f"{x:.7f}" for x in b), *low)
    holdout = []
    for j in range(128):
        n = 2*(50001+7919*j)
        c = counts(n,v)
        hi = sum(cert(c,2048))
        holdout.append((hi,n))
    print("validation upper (millionths), n:", min(holdout), max(holdout))
    print("exceeding 1/8:", [p for p in holdout if p[0]>125000])
    c = counts(max(holdout)[1],v)
    print("validation worst: real V0 V2 lower (millionths)",
          [sum(cert(c[:2]+[i*c[2]]+c[3:],2048,True)) for i in (1,0,2)])
