"""Vertical-line probe. Run with python -B probe.py. No data files."""
import os
for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
import mpmath as mp
from math import gcd, isqrt

mp.mp.dps = 32
a = 1/16
def sieve(n):
    mask = np.ones(n+1, dtype=bool)
    mask[:2] = False
    for p in range(2, int(n**.5)+1):
        if mask[p]:
            mask[p*p::p] = False
    return np.flatnonzero(mask)

pr = sieve(1000000)
def common(s):
    u = np.exp(-(1+s)*np.log(pr))
    v = (1-2*u)/((1-u)**2*(1-u*u))
    return np.prod(v) / complex(mp.zeta(1+s)**2*mp.zeta(2+2*s))

def local(n,s,base):
    divs = pr[n%pr == 0]
    tmp = n
    for p in divs:
        while tmp % p == 0:
            tmp //= p
    if tmp > 1:
        divs = np.append(divs,tmp)
    u = np.exp(-(1+s)*np.log(divs))
    return base*np.prod(1+divs*u*u/(1-2*u))

def low_coefficients(n):
    limit=isqrt(n)
    mu=np.ones(limit+1,dtype=int)
    for p in pr[pr<=limit]:
        mu[p::p]*=-1
        mu[p*p::p*p]=0
    c=np.zeros(limit+1)
    for d in range(1,limit+1):
        for e in range(1,limit//d+1):
            g=gcd(d,e)
            if n%g or not mu[d]*mu[e]:
                continue
            mod=d*(e//g)
            x=d*((n//g)*pow(d//g,-1,e//g)%(e//g))
            count=(n-2-x)//mod-(1-x)//mod
            c[d*e]+=mu[d]*mu[e]*(count-(n-3)/mod)
    return c[1:]

def prepare(n):
    # Largest prime factor and the part remaining after removing all its powers.
    big = np.zeros(n+1,np.int32)
    rem = np.arange(n+1,dtype=np.int32)
    for p in pr[pr*pr<=n]:
        big[p::p]=p
        d = int(p)
        while d<=n:
            rem[d::d] //= p
            d*=int(p)
    large = rem>1
    big[large]=rem[large]
    idx=np.arange(n+1,dtype=np.int32)
    prime=(idx==big)&(idx>=2)
    big[:2]=1
    rest=idx//big
    while True:
        same=(big[rest]==big)&(idx>1)
        if not same.any():
            break
        rest[same] //= big[same]
    depth=np.zeros(n+1,np.int8)
    levels=[]
    # Multiplying one factor per distinct prime, grouped by omega.
    cursor=idx.copy()
    while True:
        cursor=rest[cursor]
        depth+=cursor>1
        if cursor.max()<=1:
            break
    for j in range(1,int(depth.max())+1):
        k=idx[depth==j]
        levels.append((k,rest[k]))
    return np.log(big.astype(float)),levels,prime

def probe(n,grid,bases,weights):
    logs,levels,prime=prepare(n)
    rng=np.random.default_rng(20261212+n)
    pp=prime & prime[::-1]
    w=np.ones(n+1,dtype=np.int8)
    w[prime]=rng.integers(0,2,prime.sum(),dtype=np.int8)*2
    ii=np.flatnonzero(pp[:n//2])
    w[n-ii]=2-w[ii]
    if pp[n//2]:
        w[n//2]=0
    assert not np.any(pp & (w*w[::-1]!=0))
    changed=w[2:-2]*w[-3:1:-1]-1
    v=pp[2:-2]
    vals=[]
    low=low_coefficients(n)
    high=[]
    for t,base in zip(grid,bases):
        s=a+1j*t
        f=1-np.exp(-s*logs)
        for k,h in levels:
            f[k]*=f[h]
        if t==0:
            for i in (2,6,12,30,210,4096,n-2):
                ref=1.
                r=i
                for p in pr:
                    if p*p>r:
                        break
                    if r%p==0:
                        ref*=1-int(p)**(-a)
                        while r%p==0:
                            r//=p
                if r>1:
                    ref*=1-r**(-a)
                assert abs(ref-f[i])<1e-12
        terms=f[2:-2]*f[-3:1:-1]
        err=terms.sum()-(n-3)*local(n,s,base)
        vals.append([err,err-terms[v].sum(),err+np.dot(terms,changed)])
        high.append(np.array(vals[-1])-low @ np.arange(1,len(low)+1,dtype=float)**(-s))
    err=np.abs(vals)
    rms=np.sqrt(weights @ (err[:len(weights)]**2))
    q=np.sqrt(weights @ (np.abs(high[:len(weights)])**2))
    print(n,pp.sum(),'high/N^.65',np.round(q/n**.65,7),'rms/N^.65',np.round(rms/n**.65,7),
          'max/N^.65',np.round(err[len(weights):].max(0)/n**.65,7),flush=True)

if __name__=='__main__':
    # Positive half of the 128-node rule for the normalized integral.
    nodes,weights=np.polynomial.legendre.leggauss(128)
    grid=np.r_[0.75*nodes[64:],np.arange(25)/32]
    bases=[common(a+1j*t) for t in grid]
    for n in (65536,262144,524288,1001000,1048576,2097152):
        probe(n,grid,bases,weights[64:])
