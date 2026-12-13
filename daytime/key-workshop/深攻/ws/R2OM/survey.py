import os
for key in ('OMP_NUM_THREADS','NUMBA_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np, math, csv, sys
from numba import njit
from scipy.special import loggamma
from functools import lru_cache
from numpy.polynomial.polynomial import polyval
from math import log,ceil,comb
@njit
def sieve(N):
    a=np.zeros(N+1,np.uint8)
    for p in range(3,N+1,2):
        if a[p]:continue
        for m in range(p,N+1,2*p):a[m]+=1
        q=p*p
        while q<=N:
            for m in range(q,N+1,2*q):a[m]=(a[m]+1)|32
            q*=p
    for p in (3,5,7,11,13):
        for m in range(p,N+1,2*p):a[m]|=192 if p<=5 else 128
    return a
@njit
def collect(n,a,all4):
    h=np.zeros((4,18,18),np.int64)
    mask=np.zeros(n//2+1,np.uint8)
    t=n
    while t%2==0:t//=2
    p=3
    while t!=1:
        if p*p>t:p=t
        if t%p==0:
            if all4 or p>13:
                for m in range(p,n//2+1,2*p):mask[m]=1
            while t%p==0:t//=p
        p+=2
    for m in range(3,n//2+1,2):
        if mask[m]:continue
        c=a[m];d=a[n-m]; v=c|d
        i=(c&31)-1;j=(d&31)-1
        if v<128:h[0,i,j]+=1
        if all4:
            h[1,i,j]+=1
            if not v&64:h[2,i,j]+=1
            if not v&32:h[3,i,j]+=1
    for k in range(4):
        for i in range(18):
            for j in range(i,18):
                w=h[k,i,j]+h[k,j,i]
                h[k,i,j]=w;h[k,j,i]=w
    return h
def trim(h):
    t=np.flatnonzero(h.sum(1))
    return h[:1+t[-1],:1+t[-1]]
def diag(h):
    return np.bincount(np.add.outer(np.arange(len(h)),np.arange(len(h))).ravel(),weights=h.ravel())/h.sum()
def expco(t,K):
    return np.cumprod(np.r_[1.,t/np.arange(1,K+1)])
@lru_cache(None)
def binmat(d,c,r):
    return np.array([[comb(i,j)*c**(i-j)*r**j if i>=j else 0 for i in range(d)] for j in range(d)])
def k22(h,n,g=None):
    s=h.sum(1)/h.sum()
    a=s[0]; b=np.arange(len(s))@s
    f=diag(h) if g is None else diag(g)*g.sum()/h.sum()
    w=f-np.convolve(s,s)
    K=ceil(50*log(log(n)));r=1.25
    c=np.convolve(binmat(len(w),1,r)@w,expco(-2*b*r,K))[:K+1]*np.exp(-2*b)/a**2
    return abs(c[0])+abs(c[1])/r+np.linalg.norm(c[2:])/.9375,c
primes=[p for p in range(3,1001,2) if all(p%d for d in range(2,1+math.isqrt(p)))]
@lru_cache(None)
def local7(exc):
    t=np.array([1.])
    for p in primes:
        if p>97:break
        if p not in exc:t=np.convolve(t,[1-.25/(p-1)**2,.75/(p-1)**2,-.5625/(p-1)**2])
    return t
def w07(h,n):
    s=h.sum(1)/h.sum()
    a=s[0];t=np.convolve(s,s)
    z=binmat(len(t),.5,.75)
    v=z@t;u=z@diag(h)
    K=ceil(log(35000*(1+log(n))**6)/log(4/3))
    e=expco(1.5*log(a),K)/a
    model=np.convolve(v,local7(tuple(p for p in primes if p<=97 and n%p==0)))
    l=np.convolve(model,e)[:K+1]
    return [np.linalg.norm((l-np.convolve(x,e)[:K+1])[1::2]) for x in (v,u)]
@lru_cache(None)
def kernels(q,b16):
    u=(1.25 if b16 else 1.5)*np.exp(2j*np.pi*np.arange(q)/q)
    if b16:
        B=np.exp(2*(1-np.euler_gamma)*u-2*loggamma(2+u))
    else:
        B=np.ones(q,complex)
        for k in range(2,65):B*=(1+u/k)**2*np.exp(-2*u/k)
    parts={}
    for p in primes:
        if b16:
            x=2*(p-1)/(p*p-2)*u
            v=(1+x)*np.exp(-x)
        elif 7<=p<=65:
            x=u/(p-1)
            v=(1+x)/(1-x)*np.exp(-2*x)
        else:continue
        parts[p]=v;B*=v
    return u,B,parts
def energy(h,n,b16,q=256):
    u,B,parts=kernels(q,b16)
    f=diag(h)
    H=polyval(1+u,f)*np.exp(-u*(np.arange(len(f))@f))/B
    for p,v in parts.items():
        if n%p==0:H*=v
    c=np.fft.fft(H)/q
    start=2 if b16 else 3
    E=np.cumsum(abs(c[start:])**2)
    ix=np.flatnonzero(E>(225/256 if b16 else .18))
    return E[-1],(start+ix[0] if len(ix) else 0)
def sample():
    targets=set(range(1000,20001,2))|{210,2310,30030}
    targets.update(510510*j for j in range(1,196))
    for x in [510510,9699690,19399380,38798760,30030,10**6,10**7,10**8]+[2**k for k in range(15,27)]+[10**7+t for t in (1412,1718,2642,2672,2936)]:
        targets.update(x+d for d in (-30,-6,-2,0,2,6,30) if x+d<=10**8)
    targets.update(range(30030,1000001,30030))
    targets.update(2*np.random.default_rng(2207).integers(5000000,50000001,size=80))
    return targets
if __name__=='__main__':
    targets=sample()
    a=sieve(max(targets))
    print('sieved',len(targets),flush=True)
    with open('survey.csv','w',newline='') as fp:
        out=csv.writer(fp);out.writerow('n M primes R K22 k2 k3 k4 tail5 W07 L7 D7 W10 cross10 K16 cross16'.split())
        for n in sorted(targets|set(range(1000,200001,2))):
            all4=n in targets
            h=collect(n,a,all4)
            f=trim(h[0]); score,c=k22(f,n)
            row=[n,f.sum(),f[0].sum(),f[0,0],score,*c[2:5],np.linalg.norm(c[5:])]
            if all4:
                l,d=w07(trim(h[1]),n)
                row.extend([l+d,l,d,*energy(trim(h[2]),n,False),*energy(trim(h[3]),n,True)])
            out.writerow(row)
            if n%20000==0 or n%5105100==0:fp.flush();print(n,flush=True)
