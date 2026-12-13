"""K09. Use python -B k09.py. All outputs go to the current working directory."""
import os
for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[var] = "1"
import csv
from math import gcd, isqrt, log, prod, pi
import numpy as np
from scipy import fft

targets = [1000000,1000002,1000004,1000020,2500000,2500002,2500004,2500050,
           8000000,8000002,8000004,8000160]

def root(x,k):
    r = int(x**(1/k))
    while (r+1)**k <= x:
        r += 1
    while r**k > x:
        r -= 1
    return r

def tables(N):
    prime = np.ones(N+1, bool)
    prime[:2] = False
    for j in range(2,isqrt(N)+1):
        if prime[j]:
            prime[j*j::j] = False
    primes = np.flatnonzero(prime)
    # Start with one (possibly large) prime, then count small factors
    # with multiplicity, and correct if the remaining part is 1.
    left = np.arange(N+1,dtype=np.int32)
    omega = np.ones(N+1,np.int8)
    for p in primes[primes<=isqrt(N)].tolist():
        v = p
        while v<=N:
            left[v::v] //= p
            omega[v::v] += 1
            v *= p
    omega[left==1] -= 1
    assert np.array_equal(omega[1:]==1, prime[1:])
    return prime, primes, omega

def sample(n, prime, primes, omega):
    p = primes[primes<n]
    rng = np.random.Generator(np.random.PCG64(90000+n))
    keep = np.zeros(n+1,bool)
    keep[p] = rng.integers(0,2,len(p),dtype=np.int8)
    paired = p[(2*p<n)&prime[n-p]]
    keep[n-paired] = ~keep[paired]
    keep[n//2] = False
    assert not np.any(keep & keep[::-1])
    z = root(n**6,25)
    allowed = np.ones(n+1,bool)
    allowed[:root(n**19,25)+1] = False
    for q in primes[primes<=z]:
        allowed[::q] = False
    m = n-p[allowed[n-p]]
    k = omega[m]
    assert k.min()>=1 and k.max()<=4
    c = np.bincount(k,minlength=5)[1:].tolist()
    u = (2*np.bincount(k[keep[n-m]],minlength=5)[1:]).tolist()
    assert not np.any(keep[n-m] & (k==1) & keep[m])
    return p, p[keep[p]], c, u

def certificate(c, shadow):
    p,b,t,h = c
    M = sum(c)
    A,B,C = (h,b+p,6*t) if shadow else (p+h,b,6*t)
    norm2 = A*A+B*B+C*C-A*B-B*C-C*A
    ok = M>0 and 16*norm2<=M*M and 16*h<=M
    if ok:
        assert not shadow and 48*p>=5*M
    return [*c,M,norm2,norm2**0.5/M,h/M,int(ok)]

def endpoints(L,H,n):
    pts, length = [], 0.
    assert 2*H*L<n
    for q in range(1,L+1):
        numer = [a for a in range(q) if gcd(a,q)==1]
        pts.extend((a+H/n)/q for a in numer)
        length += 2*H*len(numer)/(q*n)
    return np.array(pts),length

def arcs(n,p,mult,regions,degree=14,crosscheck=False):
    w = np.zeros(n+1)
    w[p] = mult*np.log(p)
    R = float(np.sum(w[p]*w[n-p]))
    length = fft.next_fast_len(2*n+1,real=True)
    spec = fft.rfft(w,length,workers=1)
    del w
    spec *= spec
    coef = fft.irfft(spec,length,workers=1,overwrite_x=True)
    del spec
    assert abs(coef[n]-R)<1.e-7*n
    b = coef[n+1:2*n+1]+coef[n-1::-1]
    del coef
    grid = fft.next_fast_len(4*n+2,real=True)
    points = np.concatenate([x for x,_ in regions])
    j = np.rint(points*grid).astype(np.int64)
    d = points*grid-j
    v = np.zeros(grid//2+1,complex)
    freq = np.arange(1,n+1,dtype=float)
    v[1:n+1] = -0.5j*b/(pi*freq)
    if crosscheck:
        direct = sum(np.sum((b/freq)*np.sin(2*pi*x*freq))/pi for x in points)
    del b
    step = (2*pi/grid)*freq
    del freq
    f = np.zeros(len(points))
    for k in range(degree+1):
        values = fft.irfft(v,grid,norm="forward",workers=1)
        f += values[j%grid]*d**k
        del values
        if k<degree:
            v[1:n+1] *= step
            v[1:n+1] *= 1j/(k+1)
    if crosscheck:
        assert abs(f.sum()-direct)<1.e-6
    out = [R/n]
    start = 0
    for pts,measure in regions:
        out.append((R*measure+f[start:start+len(pts)].sum())/n)
        start += len(pts)
    return out

def main():
    assert fft.get_workers()==1
    prime,primes,omega = tables(max(targets))
    small = 1000
    arcs(small,primes[primes<small],1,[endpoints(7,11,small)],crosscheck=True)
    twin = 2*np.prod(1-1/(primes[1:].astype(float)-1)**2)
    with open("measure.csv","w",newline="",encoding="utf-8") as out:
        writer = csv.writer(out)
        writer.writerow("n,model,small_factors,S_approx,Q,R,H,c1,c2,c3,c4,M,norm2,rho,c4frac,pass,full_over_n,major_over_n,mid_over_n,wide_over_n,deep_over_n,mid_resid_over_n,mid_resid_over_major".split(","))
        for n in targets:
            p,u,c,h = sample(n,prime,primes,omega)
            r = root(n,3)
            q = ((n+2).bit_length()-1)**2
            H = 256*r*q
            assert H*(r+1)>=n
            factors = p[(n%p==0)&(p>2)].tolist()
            ss = twin*prod((j-1)/(j-2) for j in factors)
            regions = [endpoints(q,q,n),endpoints(r,q,n)]
            for name,ps,C,mul in [('P',p,c,1),('U*',u,h,2)]:
                cert = certificate(C,mul==2)
                print(n,name,cert,flush=True)
                full,major,mid = arcs(n,ps,mul,regions)
                assert mul==1 or full==0
                resid = full-mid
                row = [n,name," ".join(map(str,factors)),ss,q,r,H,*cert,full,major,mid,full,0,resid,resid/major]
                writer.writerow(row)
                out.flush()
                print(row[-7:],flush=True)

if __name__=="__main__":
    main()
