"""K15. OMP_NUM_THREADS=MKL_NUM_THREADS=OPENBLAS_NUM_THREADS=1; python -B experiment.py"""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from math import gcd, isqrt, log

def root(n):
    r=round(n**(1/3))
    while r**3>n: r-=1
    while (r+1)**3<=n: r+=1
    return r

def sieve(n):
    lf=np.arange(n+1,dtype=np.int32)
    for p in range(isqrt(n),1,-1):
        lf[p*p::p]=p
    P=np.flatnonzero(lf==np.arange(n+1))[2:]
    w=np.zeros(n+1)
    w[P]=np.log(P)
    return lf,P,w

def model(n,R,condition=False):
    mu=np.ones(R+1)
    phi=np.arange(R+1)
    for p in sieve(R)[1]:
        mu[p::p]*=-1
        mu[p*p::p*p]=0
        phi[p::p]-=phi[p::p]//p
    if condition:
        mu[np.gcd(n,np.arange(R+1))!=1]=0
    rho=np.zeros(n+1)
    for d in range(1,R+1):
        rho[::d]+=d*np.sum(mu[d::d]*mu[1:R//d+1]/phi[d::d])
    for j in [0,1,6,n-1,n]:
        check=sum(mu[q]/phi[q]*sum(np.cos(2*np.pi*a*(j%q)/q)
                    for a in range(q) if gcd(a,q)==1) for q in range(1,R+1))
        assert abs(check-rho[j])<1e-9
    if condition:
        units=np.gcd(n,np.arange(n+1))==1
        rho*=units*(n/units.sum())
    return rho

def samples(n,P,w,reps):
    rng=np.random.default_rng(15000+n)
    bits=rng.integers(0,2,(len(P),reps))
    labels=np.searchsorted(P,n-P)
    paired=w[n-P]>0
    i=np.flatnonzero(paired & (2*P<n))
    bits[labels[i]]=1-bits[i]
    bits[2*P==n]=0
    assert not np.any(bits[paired]*bits[labels[paired]])
    return np.column_stack((w[P],2*w[P,None]*bits,2*w[P,None]*rng.integers(0,2,bits.shape)))

def groups(M):
    b=(M.shape[0]-1)//2
    return np.array([M[0], M[1:1+b].mean(0), M[1+b:].mean(0)])

def discrepancy(n,P,w,Y):
    # Exact max interval discrepancy along each progression (range of prefix sums).
    s=np.zeros((n+1,Y.shape[1]),np.int16)
    s[P]=np.rint(Y/w[P,None]-1)
    peak=np.zeros(Y.shape[1],np.int16)
    for q in range(1,n+1):
        if n//q+1 <= peak.min():
            break
        a=np.pad(s,((q,(-n-1)%q),(0,0))).reshape(-1,q,Y.shape[1])
        v=a.cumsum(axis=0,dtype=np.int16)
        peak=np.maximum(peak,(v.max(axis=0)-v.min(axis=0)).max(axis=0))
    return peak

def spectral(n):
    lf,P,w=sieve(n)
    r=root(n)
    assert 2*256*r*((n+2).bit_length()-1)**2 >= n
    H=2*r
    assert 2*H*r<n
    h=np.arange(n+1)
    kernel=np.zeros(n+1)
    kernel[0]=1.
    for q in range(1,r+1):
        c=sum(np.cos(2*np.pi*a*(h%q)/q) for a in range(q) if gcd(a,q)==1)
        t=2*H/(q*n)
        kernel-=t*np.sinc(t*h)*c
    j=np.arange(n+1)
    K=kernel[np.abs(j[:,None]+j-n)]
    eig=np.linalg.eigvalsh(K)
    B=K[np.ix_(P,P)]
    val,V=np.linalg.eigh(B)
    Y=samples(n,P,w,256)
    Y2=(V.T@Y)**2
    neg=val< -1.e-8
    vals=np.column_stack((Y2[neg].sum(0)/Y2.sum(0),(-np.minimum(val,0)@Y2)/n,val@Y2/n))
    Yfull=np.zeros((n+1,Y.shape[1]))
    Yfull[P]=Y
    total=(Yfull*Yfull[::-1]).sum(0)
    assert np.max(abs(total[1:257]))==0
    assert np.max(abs(vals[:,2]-(Y*(B@Y)).sum(0)/n))<1e-9
    frac=.5*(1-total/(Yfull**2).sum(0))
    weighted=((Yfull*(K@Yfull)[::-1]).sum(0)/n-vals[:,2])/2
    print('spectrum n,R,D measure,#full <=-.9,#primes,#prime <-1e-8,#prime <=-.9,prime min,max',
          n,r,kernel[0],sum(eig<=-.9),len(P),neg.sum(),sum(val<=-.9),val[0],val[-1])
    print('P,U,random: prime neg frac,prime neg/n,signed/n,full neg frac,full neg/n')
    print(groups(np.column_stack((vals,frac,weighted))))
    print('signed/n std U,random',vals[1:257,2].std(),vals[257:,2].std())
    peak=discrepancy(n,P,w,Y[:,1:257])
    i=1+peak.argmin()
    print('min discrepancy, index, prime frac,prime neg/n,signed/n,full frac,full neg/n',
          peak.min(),i,vals[i],frac[i],weighted[i])

def rows(n,condition=True,probe=False):
    lf,P,w=sieve(n)
    R=root(n)
    rho=model(n,R,condition)
    m=np.arange(n+1)
    L=np.log(np.maximum(1,m))
    rows=np.where((lf!=m)&(lf>=2),lf,0)
    if condition:
        rows[np.gcd(n,m)!=1]=0
    A=np.bincount(rows,weights=L*L)
    I=np.flatnonzero(A)[1:]
    if not condition:
        assert abs(A[I].sum()+w@w-L@L)<1.e-5
    def test(y):
        x=(y-rho)[::-1]
        a=np.bincount(rows,weights=L*x)[I]
        v=(a*a/A[I]).sum()
        cross=w@x
        assert abs(L@x-a.sum()-cross-(L-w)[rows==0]@x[rows==0])<1e-5
        vp=(np.maximum(a,0)**2/A[I]).sum()
        return [v*log(n)**2/n,np.sqrt(v*A[I].sum())/n,a.sum()/n,cross/n,
                (y-w)@(y-w)/(w@w),np.sqrt(vp*A[I].sum())/n]
    if probe:
        return test(w)[-1]
    Y=samples(n,P,w,8)
    y=np.zeros(n+1)
    res=[]
    for sample in Y.T:
        y[P]=sample
        res.append(test(y))
    print('rows n,R,condition, log^2 V/n, bound/n, sum/n, mixed/n, prime mismatch, positive bound/n (P,U,random)',n,R,condition)
    print(groups(np.array(res)))

if __name__=='__main__':
    np.set_printoptions(precision=6,suppress=True)
    for n in [512,1024,2048,2310]:
        spectral(n)
    for n in [2**14,2**16,2**18,2**20,2**22,2**20-2,2**20+2,2310*454]:
        rows(n)
    rows(2310*454,False)
    # Exploratory follow-up. Reject the finite screen if the maximum reaches 0.5.
    grid=list(range(2**18,2**18+256,2))+[510510,1021020,1531530,2042040,4084080]
    bounds=np.array([rows(n,probe=True) for n in grid])
    print('additional positive test count, min, median, max, argmax, count >=0.5',
          len(grid),bounds.min(),np.median(bounds),bounds.max(),grid[bounds.argmax()],sum(bounds>=.5))
