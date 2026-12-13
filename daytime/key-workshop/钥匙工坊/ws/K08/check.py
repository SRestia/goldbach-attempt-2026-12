"""K08 finite checks. Run with OMP_NUM_THREADS=1 and python -B."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import math
import numpy as np

targets = (96996900, 99999998, 100000000, 100000002, 100000004, 134217728)
limit = max(targets)
omega = np.zeros(limit+1, dtype=np.uint8)
for p in range(2, math.isqrt(limit)+1):
    if omega[p]:
        continue
    q = p
    while q <= limit:
        omega[q::q] += 1
        q *= p
# Account for the one possible prime > sqrt(limit) via a second sieve.
prime = np.ones(limit+1, dtype=bool)
prime[:2] = False
for p in range(2, math.isqrt(limit)+1):
    if prime[p]:
        prime[p*p::p] = False
for k in range(1, math.isqrt(limit)+1):
    first = k*(math.isqrt(limit)+1)
    if first <= limit:
        omega[first::k] += prime[math.isqrt(limit)+1:limit//k+1]
assert np.array_equal(omega == 1, prime)
assert prime[:100000001].sum() == 5761455
assert all(np.array_equal(omega[p::p], omega[1:limit//p+1]+1)
           for p in np.flatnonzero(prime[:101]))
small = [int(p) for p in np.flatnonzero(prime[:128]) if int(p)**43 <= limit**10]
del prime
first_hit = np.empty(limit+1, dtype=np.uint8)

def kl(pt, qt):
    return sum(x*math.log(x/y) for x,y in zip(pt,qt) if x)

def measures(hist, primes, shared):
    all_counts = hist.sum(axis=0)
    initial = all_counts.copy()
    v = b = b_shared = 0.
    for i,p in enumerate(primes):
        hit = hist[p]
        rest = all_counts-hit
        if hit.sum():
            def sign_dist(row):
                f = row[::2].sum()/row.sum()
                return (f,1-f)
            avg = sign_dist(all_counts)
            left = sign_dist(rest)
            h = hit.sum()/all_counts.sum()
            info = h*kl(sign_dist(hit),avg)+(1-h)*kl(left,avg)
            b += math.sqrt(2*h*max(info,0)/(1-h))
            v += 2*abs(left[0]-avg[0])
        if i+1 == shared:
            b_shared = b
        all_counts = rest
    def bias(row):
        return 2*row[::2].sum()/row.sum()-1
    M = all_counts.sum()
    a = all_counts @ np.arange(64)/(2*M)-1
    c, c0 = bias(all_counts), bias(initial)
    g = all_counts[2]
    lower = .75-a+c/4
    assert abs(c-c0) <= v+1e-10 and v <= b+1e-10 and lower <= g/M+1e-10
    assert all_counts[9:].sum() == 0
    return [M,g,c0,v,b,abs(c0)+b,c,a,lower,g/M,b_shared,b-b_shared]

def experiment(n):
    active = [p for p in small if p**43 <= n**10]
    shared = [p for p in active if (n//2)%p==0]
    ps = shared+[p for p in active if p not in shared]
    first_hit[:n+1] = 127
    for i in reversed(range(len(ps))):
        first_hit[ps[i]:n+1:ps[i]] = i
    rng = np.random.default_rng(n)
    names = ('true','orient','indep','selberg','reflect')
    tally = {k:np.zeros((128,64),np.int64) for k in names}
    for lo in range(2,n//2+1,1000000):
        hi = min(n//2+1,lo+1000000)
        x, y = omega[lo:hi], omega[n-hi+1:n-lo+1][::-1]
        t = x+y
        hit = np.minimum(first_hit[lo:hi],first_hit[n-hi+1:n-lo+1][::-1])
        idx = hit.astype(np.int32)*64+t
        base = np.full_like(x,2)
        if hi == n//2+1:
            base[-1] = 1
        l,r = rng.integers(0,2,size=(2,len(x)),dtype=np.uint8)
        if hi == n//2+1:
            r[-1] = l[-1]
        independent = np.where(x==1,2*l,1)*np.where(y==1,2*r,1)
        wt = (1, np.where(t==2,0,independent), independent,
              4*((x%2==0)&(y%2==0)), 2*(t%2))
        for k,w in zip(names,wt):
            tally[k] += np.bincount(idx,base*w,minlength=8192).astype(np.int64).reshape(128,64)
    assert tally['true'].sum()==n-3
    for k in names:
        m,g,*data=measures(tally[k],range(len(ps)),len(shared))
        print(n,max(ps),k,m,g,*[f'{u:.7f}' for u in data],sep=',')

print('N,max_p,model,M,G,C0,V,B,J,C,A,lower,G_over_M,B_shared,B_tail')
for n in targets:
    experiment(n)
