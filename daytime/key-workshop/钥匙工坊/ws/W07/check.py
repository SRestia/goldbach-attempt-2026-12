"""W07. Run with OMP_NUM_THREADS=1 and python -B check.py in this directory."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import csv
import numpy as np
from math import sqrt, log, ceil

R = .75
t = .5 / R
cut = sqrt(1-t**4)/(2*t)
grid = sorted(set([2**j for j in range(10, 24)] +
                  [10**j for j in range(3, 8)] +
                  [2310, 30030, 510510, 9699690] +
                  list(range(10000, 110000, 1000)) +
                  list(range(1000000, 11000000, 500000))))

def omega_sieve(limit):
    a = np.zeros(limit+1, dtype=np.uint8)
    for p in range(3, limit+1, 2):
        if a[p] == 0:
            v = p
            while v <= limit:
                a[v::2*v] += 1
                v *= p
    return a

def population(n, omega):
    # Reduced residues, excluding 1 and n-1
    use = np.ones(n//2, dtype=bool)
    use[0] = use[-1] = False
    d = n
    while d%2 == 0:
        d //= 2
    p = 3
    while p*p <= d:
        if d%p == 0:
            use[p//2::p] = False
            while d%p == 0:
                d //= p
        p += 2
    if d > 1:
        use[d//2::d] = False
    assert np.array_equal(use, use[::-1])
    return omega[1:n:2][use] - 1

def covariance(k, weight):
    # F(z) = z^k + (1-w)(z^(k+1) - z^k). Always use the real marginal as baseline.
    h = np.bincount(k)/len(k)
    s = k+k[::-1]
    j = np.bincount(s)/len(k)
    if weight is not None:
        v = 1.0-weight
        j = (np.pad(j, (0,2))
             + np.convolve(np.bincount(s, v+v[::-1])/len(k), [-1,1,0])
             + np.convolve(np.bincount(s, v*v[::-1])/len(k), [1,-2,1]))
    h2 = np.convolve(h,h)
    length = max(len(j),len(h2))
    return np.pad(j,(0,length-len(j)))-np.pad(h2,(0,length-len(h2)))

small = [p for p in range(3,98,2) if all(p%d for d in range(2,int(sqrt(p))+1))]

def taylor_test(c,rho,n,h):
    # Coefficients in u, where z=1/2+3u/4.
    J = ceil(log(35000*(1+log(n))**6)/log(4/3))
    def shift(poly):
        a = np.array([poly[-1]])
        for v in poly[-2::-1]:
            a = np.convolve(a,[.5,R])
            a[0] += v
        return a
    exponent = np.empty(J+1)
    exponent[0] = 1/rho
    for j in range(1,J+1):
        exponent[j] = exponent[j-1]*2*R*log(rho)/j
    local = np.array([1.])
    for p in small:
        if n%p:
            local = np.convolve(local,np.array([1.,0.,0.])-np.array([.25,-R,R**2])/(p-1)**2)
    local[0] -= 1
    m = shift(h)
    l = np.convolve(exponent,np.convolve(local,np.convolve(m,m)))[:J+1]
    g = np.convolve(exponent,shift(c))[:J+1]
    return J, float(np.linalg.norm(l[1::2])+np.linalg.norm((g-l)[1::2]))

def energy(c, rho, points, n, h):
    u = R*np.exp(2j*np.pi*np.arange(points)/points)
    def g(z):
        factor = np.exp(2*(z-1)*np.log(rho))
        local = np.ones_like(z)
        for p in small:
            if n%p:
                local *= 1-((1-z)/(p-1))**2
        return np.array([factor*np.polynomial.polynomial.polyval(z,c),
                         factor*np.polynomial.polynomial.polyval(z,h)**2*(local-1)])
    odd, main = (g(.5+u)-g(.5-u))/2
    return np.array([sqrt(np.mean(abs(v)**2)) for v in [odd,main,odd-main]])

def evaluate(n, omega):
    k = population(n,omega)
    prime = k == 0
    rho = prime.mean()
    pairs = prime & prime[::-1]
    flags = np.random.default_rng(700000+n).integers(2,size=len(k),dtype=np.int8)
    half = len(k)//2
    flags[half:] = np.where(pairs[half:],1-flags[:half][::-1],flags[half:])
    assert not np.any(pairs & flags & flags[::-1])
    row = dict(n=n, population=len(k), primes=prime.sum(), ordered_pairs=pairs.sum())
    maxdiff = 0
    h = np.bincount(k)/len(k)
    lam = np.where(k%2==0,-1,1).astype(np.int8)
    for label,w in [('P',None),('U',np.where(prime,2*flags,1)),('Selberg',1+lam),('reflection',1-lam*lam[::-1]),('erase',1-pairs)]:
        c = covariance(k,w)
        a = energy(c,rho,128,n,h)
        b = energy(c,rho,256,n,h)
        maxdiff = max(maxdiff,max(abs(a-b)))
        expected = pairs.mean() if label=='P' else 0
        assert abs(c[0]+rho**2-expected)<1e-12 and abs(c.sum())<1e-12
        row[label+'_ratio'] = float(b[0]/cut)
        row['main'] = float(b[1])
        row[label+'_error'] = float(b[2])
        row[label+'_sum'] = float(b[1]+b[2])
        row['J'],row[label+'_finite'] = taylor_test(c,rho,n,h)
    row['abs_diff'] = maxdiff
    return row

if __name__ == '__main__':
    print("threshold",cut,flush=True)
    omega = omega_sieve(max(grid))
    rows = [evaluate(n,omega) for n in grid]
    with open('check.csv','w',encoding='utf-8',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(len(rows), max(r['abs_diff'] for r in rows))
    print('max finite vs integral',max(abs(r[name+'_sum']-r[name+'_finite']) for r in rows for name in ['P','U','Selberg','reflection','erase']))
    for label in ['P','U','Selberg','reflection','erase']:
        values = [(r[label+'_finite'],r['n']) for r in rows]
        print(label,min(values),max(values),'<=.48',sum(x<=.48 for x,n in values))
    for start in [1000,10000,1000000]:
        tail = [r for r in rows if r['n']>=start]
        print("n >=", start,len(tail))
        for name in ['P_ratio','main','P_error','P_sum','U_sum','Selberg_sum','reflection_sum','erase_sum']:
            values = [(r[name],r['n']) for r in tail]
            print(name,min(values),max(values),'<=1/2',sum(x<=.5 for x,n in values))
