"""Fixed-even-N half-interval tests. Run python -B probe_ha.py in HA."""
import os
for v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ[v] = '1'
import csv
from math import log, sqrt, exp
import numpy as np
from numba import njit


@njit
def sieve(limit):
    # At odd n, sign gives lambda. Magnitude 1 = squarefree composite or 1,
    # 2 = non-squarefree, 3 = prime. Euler's linear sieve on odds.
    tag = np.zeros((limit+1)//2, np.int8)
    tag[0] = 1
    primes = np.empty(limit//10 + 1000, np.int32)
    count = 0
    for d in range(3, limit+1, 2):
        if tag[d//2] == 0:
            tag[d//2] = -3
            primes[count] = d
            count += 1
        t = int(tag[d//2])
        s = 1 if t < 0 else -1
        for j in range(count):
            q = int(primes[j])
            r = d*q
            if r > limit:
                break
            if d % q == 0:
                tag[r//2] = 2*s
                break
            tag[r//2] = 2*s if abs(t) == 2 else s
    return tag, primes[:count]


@njit
def evaluate(N, tag, primes, logs, rough):
    np.random.seed(N+2612)
    a = np.zeros(12)
    for i in range(-1, len(primes)):
        p = 2 if i == -1 else int(primes[i])
        if 2*p >= N:
            break
        w = log(2.) if i == -1 else logs[i]
        r = N-p
        n = r
        while n%2 == 0:
            n //= 2
        t = int(tag[n//2])
        l = -1 if t < 0 else 1
        # Pull out the 2-adic valuation separately.
        m = r
        while m%2 == 0:
            l = -l
            m //= 2
        mu = 0 if r%4 == 0 or abs(t) == 2 else l
        pair = r == n and t == -3
        u = 2*(np.random.random() < .5)
        ind = 2*(np.random.random() < .5)
        a[0] += w*mu
        a[1] += w*l
        a[2] += w*(2*(np.random.random() < .5)-1)
        a[3] += w*ind*mu
        # On the upper half, orient each prime pair opposite to its lower prime.
        a[4] += w*u*mu
        a[5] += w*u*(1 if pair else mu)
        a[6] += w*(mu + mu*mu)
        a[7] += w*pair
        if r == n and rough[r//2]:
            a[8] += w*mu
            a[9] += w*mu*mu
            a[10] += w*(1+mu)*mu
            a[11] += w*u*(1 if pair else mu)
    return a


def check(tag):
    for n in range(1, 30000, 2):
        m, d, e, sf = n, 3, 0, True
        while d*d <= m:
            if m % (d*d) == 0:
                sf = False
            while m%d == 0:
                m //= d
                e += 1
            d += 2
        e += (m > 1)
        assert tag[n//2] == (-1)**e*(3 if e == 1 else 1 if sf else 2)


def summarize():
    data = np.loadtxt("samples.csv", delimiter=",", skiprows=1)
    flags = np.ones(1000001, np.bool_)
    for i in range(2,1001):
        if flags[i]:
            flags[i*i::i] = False
    odd_primes = np.flatnonzero(flags)[3:]
    twin = np.prod(1.-1./(odd_primes-1)**2)
    def singular(n):
        prod = 2*twin
        for d in range(2, int(sqrt(n))+1):
            if n%d:
                continue
            if d>2:
                prod *= (d-1)/(d-2)
            while n%d == 0:
                n //= d
        if n>2:
            prod *= (n-1)/(n-2)
        return prod
    N = data[:,1]
    L = np.log(N)
    S = np.array([singular(int(n)) for n in N])
    normalized = data[:,2:] * (L/N)[:,None]
    x = normalized * (2/S)[:,None]
    print('C2, extrema in M units', twin, abs(x).min(0), abs(x).max(0))
    print('rough negative count', (x[:,8]<0).sum())
    for scale in np.unique(data[:,0]):
        mask = data[:,0] == scale
        print(scale, 'in M units', np.median(abs(x[mask]),axis=0))
        for v in (normalized, normalized/np.sqrt(L[:,None])):
            print(np.quantile(abs(v[mask]), [.5,.9,1],axis=0))


if __name__ == '__main__':
    import sys
    if '--summary' in sys.argv:
        summarize()
        raise SystemExit
    tag, primes = sieve(10**9)
    check(tag)
    assert len(primes)+1 == 50847534
    logs = np.log(primes[primes < 5*10**8].astype(float))
    names = ['mu','lambda','random','half','U_source','U_both','reflection','pair',
             'rough_mu','rough_abs','rough_plus','rough_U_both']
    with open('samples.csv','w',encoding='utf-8',newline='') as out:
        c = csv.writer(out)
        c.writerow(['scale','N',*names])
        for scale in (10**7,10**8,10**9):
            rows = []
            largest = min(10**9,scale + 2*19*1009)
            rough = np.ones(largest//2, np.bool_)
            ceiling = exp(sqrt(log(scale)))
            for q in primes:
                if q > ceiling:
                    break
                rough[q//2::q] = False
            for j in range(20):
                N = scale + (1 if scale < 10**9 else -1)*2*j*1009
                assert int(exp(sqrt(log(N)))) == int(ceiling)
                a = evaluate(N, tag, primes, logs, rough)
                assert abs(a[8]+a[9]-a[10]) < 1.e-4
                c.writerow([scale,N,*a])
                rows.append(abs(a)*log(N)/N)
                if N == 10**7:
                    print(N,a,flush=True)
            out.flush()
            print(scale, names, np.quantile(rows,[.5,.9,1],axis=0),flush=True)
    summarize()
