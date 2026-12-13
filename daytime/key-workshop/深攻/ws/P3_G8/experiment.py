"""Fixed-reflection G8 test. Run with -B and OMP_NUM_THREADS=1."""
import os
os.environ['OMP_NUM_THREADS']='1'
os.environ['NUMBA_NUM_THREADS']='1'
import math as M
import csv, time
import numpy as np
from numba import njit

def primes(n):
    b=np.ones(n+1,bool)
    b[:2]=False
    for p in range(2,M.isqrt(n)+1):
        if b[p]: b[p*p::p]=False
    return np.flatnonzero(b).astype(np.int64)

@njit
def segment(start,size,ps,fa,fd,L,z):
    # All odd numbers, including 1 (explicitly excluded later).
    rem=np.arange(start,start+size*2,2,dtype=np.int64)
    a=np.full(size,L/.25)
    d=np.full(size,L/.79)
    om=np.zeros(size,np.int8)
    lam=np.ones(size,np.int8)
    mu=np.ones(size,np.int8)
    rough=np.ones(size,np.int8)
    prime=np.ones(size,np.int8)
    for j in range(1,len(ps)):
        p=ps[j]
        if p*p>start+2*size-2: break
        first=(-start)%p
        if first%2: first+=p
        for i in range(first//2,size,p):
            prime[i]=int(start+2*i==p)
            a[i]*=fa[j]
            d[i]*=fd[j]
            om[i]+=1
            lam[i]*=-1
            mu[i]*=-1
            if p<=z: rough[i]=0
            v=rem[i]//p
            while v%p==0:
                mu[i]=0
                lam[i]*=-1
                v//=p
            rem[i]=v
    for i in range(size):
        if rem[i]>1:
            t=M.log(rem[i])/L
            a[i]*=-M.expm1(-.25*t)
            d[i]*=-M.expm1(-.79*t)
            lam[i]*=-1
            mu[i]*=-1
            om[i]+=1
            if rem[i]<=z: rough[i]=0
    return a,d,om,lam,mu,rough,prime

@njit
def window(x):
    t=2.e8*x-1.
    if t<=0: return 0.
    if t>=1: return 1.
    a=M.exp(-1./t)
    return a/(a+M.exp(-1./(1.-t)))

@njit
def run(N,ps,fa,fd,L,z,invV,block,seed):
    np.random.seed(seed)
    res=np.zeros((2,16))
    for start in range(1,N//2,2*block):
        size=min(block,(N//2-start+1)//2)
        if not size: break
        left=segment(start,size,ps,fa,fd,L,z)
        right=segment(N-start-2*(size-1),size,ps,fa,fd,L,z)
        h=np.zeros_like(res)
        for i in range(size):
            j=size-1-i
            m=start+2*i
            if m==1 or M.gcd(m,N)!=1: continue
            w=window(m/N)**2
            pl,pr=left[6][i],right[6][j]
            il,ir=1,1
            if pl: il=2*np.random.randint(2)
            if pr: ir=2*np.random.randint(2)
            ul,ur=il,ir
            if pl and pr: ur=2-ul
            ha=invV*left[5][i]*(1+right[4][j]*right[5][j])
            ll,lr=1+left[3][i],1+right[3][j]
            k=left[2][i]+right[2][j]
            pp=pl*pr*M.log(m)*M.log(N-m) if pl and pr else 0.
            for b in range(2):
                x=left[0][i] if b==0 else left[1][i]
                y=right[0][j] if b==0 else right[1][j]
                h[b,0]+=w*(x-1)*(y-1)
                h[b,1]+=w*(ul*x-1)*(ur*y-1)
                h[b,2]+=w*(ll*x-1)*(lr*y-1)
                h[b,3]+=w*(ha-1)*(y-1)
                h[b,4]+=w*(il*x-1)*(ir*y-1)
                h[b,5]+=w*x*y
                h[b,6]+=w*ul*ur*x*y
                h[b,7]+=w*ll*lr*x*y
                h[b,8]+=w*ha*y
                h[b,9]+=w*il*ir*x*y
                h[b,10]+=w*pp
                h[b,11]+=w*x*y*pl*pr
                h[b,12]+=w*x*y*(k==3)
                h[b,13]+=w*(x+y)
                h[b,14]+=w
                h[b,15]+=w*((x-1)**2+(y-1)**2)*.5
        res+=h
    return res

names='D DU Dlambda DHA2 Drand Q QU Qlambda QHA2 Qrand Q0pp Qpp Q3 cross base energy'.split()
def sample(N,block=32768):
    L=M.log(N)
    assert L/100<1 and N%2==0
    ps=primes(M.isqrt(N))
    z=M.exp(M.sqrt(L))
    invV=1/np.prod(1-1/ps[ps<=z])
    S=2*.6601618158468696
    rest=N
    for p in ps:
        if rest%p: continue
        if p>2: S*=(p-1)/(p-2)
        while not rest%p: rest//=int(p)
    if rest>1: S*=(rest-1)/(rest-2)
    t=np.log(ps)/L
    out=run(N,ps,-np.expm1(-.25*t),-np.expm1(-.79*t),L,z,invV,block,20261212+N)* (2/(N*S))
    assert np.max(np.abs(out[:,0]-out[:,5]+out[:,13]-out[:,14]))<1.e-9
    return S,out

if __name__=='__main__':
    start=time.monotonic()
    with open('samples.csv','w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['N','S','u']+names)
        for N in [2**k for k in range(20,31)]+[8168160,38798760,223092870]:
            S,out=sample(N)
            for u,row in zip((.25,.79),out): writer.writerow([N,S,u,*row])
            f.flush()
            print(N,round(S,6),out[:,0],out[:,5],round(time.monotonic()-start,1),flush=True)
