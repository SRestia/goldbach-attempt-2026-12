"""Exact index scan with floating point FFT and direct checks."""
import math, csv, numpy as np
from scipy.fft import rfft, irfft
from probe import sieve, factor, njit

@njit
def adjust(z,mu,logs,s,ps):
    for p in ps:
        if p>2:
            for i in range(2*p,len(s),2*p): s[i]*=(p-1.)/(p-2.)
    for n in range(4,len(s),2):
        a=.499*logs[n]
        lo=int(n**.499); hi=int(n**.502)
        shift=0.
        for d in range(1,hi+1):
            r=n-d
            shift+=(a-logs[d])*(a-logs[r])*mu[d]*mu[r]*(1+(d<=lo))
        z[n]-=shift

def scan(K):
    ps,pr,mu,lam,f=sieve(K)
    logs=np.log(np.maximum(1,np.arange(K+1)))
    w=pr*logs; y=np.zeros(K+1)
    # Pair m < r exactly once at the first bit where they differ.
    for b in (2**j for j in range(int(math.log2(K)))):
        for j in range(0,K,2*b*max(1,2**17//b)):
            end=min(K,j+2*b*max(1,2**17//b))
            if 2*j+b>K: break
            x=w[j:end].reshape(-1,2*b)[:,:b]
            v=mu[j:end].astype(float).reshape(-1,2*b)[:,b:]
            a=irfft(rfft(x,n=2*b)*rfft(v,n=2*b))
            ids=(2*j+b+4*b*np.arange(len(a))[:,None])+np.arange(2*b)
            use=ids<=K
            y[ids[use]]+=a[use]
    a=.499*logs
    u=rfft(mu[:K].astype(float),n=2*K); v=rfft(mu[:K]*logs[:K],n=2*K)
    z=a*a*irfft(u*u)[:K+1]-2*a*irfft(u*v)[:K+1]+irfft(v*v)[:K+1]
    s=np.full(K+1,1.320323631693739)
    adjust(z,mu,logs,s,ps)
    ns=np.arange(4,K+1,2)
    y[ns]*=logs[ns]/(ns*s[ns]); z[ns]*=logs[ns]**2/ns
    checks=0; err=0.
    for row in csv.DictReader(open('samples.csv')):
        n=int(row['N'])
        if n<=K:
            checks+=1;err=max(err,abs(y[n]-float(row['Y'])),abs(z[n]-float(row['Z'])))
    print('compared',checks,'max abs diff',err)
    assert err<1e-6
    for l,h in [(4,10000),(10000,100000),(100000,1000000),(1000000,K+1)]:
        for key,arr in [('Y',y),('Z',z)]:
            ii=ns[(ns>=l)&(ns<h)]
            v=arr[ii];n=ii[np.abs(v).argmax()]
            d=np.arange(1,n);r=n-d
            if key=='Y':
                check=np.sum(w[d]*mu[r]*(d<r))*logs[n]/n/factor(n)[0]
            else:
                check=np.sum((a[n]-logs[d])*(a[n]-logs[r])*mu[d]*mu[r]*(d>n**.502)*(r>n**.499))*logs[n]**2/n
            assert abs(check-arr[n])<1e-6
            print(l,h,key,len(v),'mean, rms, abs50, abs95, min, max, worst, n, factors, >.25, >.5',
                  v.mean(),np.sqrt((v*v).mean()),*np.quantile(abs(v),[.5,.95]),v.min(),v.max(),check,n,factor(n)[1],sum(abs(v)>.25),sum(abs(v)>.5))
if __name__=='__main__':scan(2**22)
