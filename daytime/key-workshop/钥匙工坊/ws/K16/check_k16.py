"""K16. Run with OMP_NUM_THREADS=1 and Python -B. No file output."""
import numpy as np
from scipy.special import loggamma

targets = [2**k + j for k in (16,18,20,22,24) for j in (0,2,6,30)]
targets += [30030,510510,9699690]
X = max(targets)
omega = np.zeros(X+1, dtype=np.uint8)
sf = np.ones(X+1, dtype=bool)
for p in range(2, X+1):
    if omega[p] == 0:
        omega[p::p] += 1
        sf[p*p::p*p] = False
primes = np.flatnonzero((omega[:10001] == 1) & sf[:10001])
R = 1.25
u = R * np.exp(2j*np.pi*np.arange(1024)/1024)

def energy(hist, kernel):
    mass = hist.sum()
    if mass == 0:
        return np.inf
    mean = np.dot(hist, np.arange(len(hist))) / mass
    values = np.polynomial.polynomial.polyval(1+u, hist/mass)
    delta = values * np.exp(-mean*u) / kernel - 1
    a = abs(delta)**2
    assert abs(a.mean()-a[::4].mean()) < 1e-9
    return a.mean()

def check_divisors(n, idx, h, kernel):
    # Count the marked squarefree divisors without using the prime-pair bin.
    from math import comb
    counts = np.zeros((2, len(h)+3),dtype=np.int64)
    for m in idx:
        divs = [1]
        for a in (int(m),n-int(m)):
            for p in primes:
                p = int(p)
                if p*p > a:
                    break
                if a%p == 0:
                    divs += [d*p for d in divs]
                    a //= p
            if a > 1:
                divs += [d*a for d in divs]
        for i,d in enumerate(divs):
            j = i.bit_count()
            if j >= 3:
                counts[int(d**10>n**9),j] += 1
    beta = np.dot(h,np.arange(len(h))) / len(idx)
    den = (1+u)**2 * kernel * np.exp(beta*u)
    energies = []
    total = counts.sum(axis=0)
    for j in range(3,len(total)):
        assert total[j] == sum(comb(i+2,j)*a for i,a in enumerate(h))
    for row in (counts[0],total):
        f = (1+u)**2
        for j in range(3,len(row)):
            f += row[j]/len(idx) * (u**j+(-1)**j*((2-j)*u+(1-j)*u**2))
        energies.append(np.mean(abs(f/den-1)**2))
    assert abs(energies[1]-energy(h,kernel)) < 1e-9
    print("D test",n,counts.sum(axis=1),energies)

def evaluate(n):
    rest = n
    mask = sf[2:n-1] & sf[n-2:1:-1]
    for p in primes[n % primes == 0]:
        mask[(-2)%p::p] = False
        while rest % p == 0:
            rest //= p
    if rest > 1:
        mask[(-2)%rest::rest] = False
    x = omega[2:n-1][mask]
    y = omega[n-2:1:-1][mask]
    t = x+y-2
    h = np.bincount(t)
    removed = h.copy()
    removed[0] = 0
    rng = np.random.default_rng(n)
    idx = np.flatnonzero(mask)+2
    # Thin prime inputs only. The second copy forbids reflected pairs.
    w = np.ones(len(x),dtype=np.uint8)
    w[x==1] = 2*rng.integers(0,2,(x==1).sum())
    independent = np.bincount(t,weights=w*w[::-1])
    pp = (x==1)&(y==1)
    w[pp] = 2*(idx[pp] < n//2)
    shadow = np.bincount(t,weights=w*w[::-1])
    assert shadow[0] == 0 and np.array_equal(x,y[::-1])
    even = np.bincount(t,weights=4*((x%2==0)&(y%2==0)))
    reflection = np.bincount(t,weights=2*(t%2==1))
    v = primes[(n%primes!=0)&(primes<=1000)].astype(float)
    b = 2*(v-1)/(v*v-2)
    kernel = np.exp(2*((1-np.euler_gamma)*u-loggamma(2+u))
                    + (np.log1p(u[:,None]*b)-u[:,None]*b).sum(axis=1))
    if n in (30030,65536,262144):
        check_divisors(n,idx,h,kernel)
    return [energy(a,kernel) for a in (h,independent,shadow,even,reflection,removed)]

res = np.array([evaluate(n) for n in targets])
print("N  true independent shadow even reflection removed")
for n,row in zip(targets,res):
    print(n,*(f"{v:.6f}" for v in row))
print("min",res.min(axis=0))
print("max",res.max(axis=0))
print("threshold",R**2*(R**2-1))
