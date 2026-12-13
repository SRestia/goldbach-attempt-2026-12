"""Finite diagnostic for the centered Omega generating polynomial. Run with -B."""
import os
os.environ['OMP_NUM_THREADS']='1'
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
import numpy as np
import math,sys

def sieve(n):
    o = np.zeros(n+1, dtype=np.uint8)
    for p in range(2,n+1):
        if not o[p]:
            d = p
            while d<=n:
                o[d::d]+=1
                d*=p
    return o

def hist(n,o):
    rng=np.random.default_rng(n)
    H=np.zeros((6,64), dtype=np.int64)
    for i in range(2,n//2,500000):
        a=np.arange(i,min(i+500000,n//2))
        a=a[(np.gcd(a,n)==1) & (np.gcd(a%30*((n-a)%30),30)==1)]
        x,y=o[a],o[n-a]
        j=x+y-2
        pp=j==0
        one=(x==1)^(y==1)
        b=(~pp).astype(np.int8)
        u=b.copy()
        u[one]=2*rng.integers(0,2,np.sum(one))
        for k,w in enumerate([None,b,u,2-(x%2+y%2),2*(j%2),b+2*pp]):
            H[k]+=np.bincount(j,weights=w,minlength=64).astype(np.int64)
    return H

def calc(n,H,r,grid=1024):
    t=r*np.exp(2j*np.pi*np.arange(grid)/grid)
    B=np.ones_like(t)
    for k in range(2,65):
        u=t/k
        B*=(1+u)**2*np.exp(-2*u)
        p=k+1
        if p>5 and n%p and all(p%d for d in range(2,math.isqrt(p)+1)):
            B*=(1+u)/(1-u)*np.exp(-2*u)
    C=H/H.sum(axis=1)[:,None]
    a=C@np.arange(64)
    F=np.polynomial.polynomial.polyval(1+t,C.T)
    G=F*np.exp(-a[:,None]*t)/B
    U=np.fft.fft(G,axis=1)/grid
    E=(abs(U[:,3:grid//2])**2).sum(axis=1)
    return E
def series(n,H,r,L=128):
    dtype=np.longdouble
    C=H.astype(dtype)/H.sum(axis=1)[:,None]
    a=C@np.arange(64)
    # L_j = j [t^j] log(exp(-at)/B)
    V=np.zeros((len(H),L+1),dtype=dtype)
    V[:,1]=-a
    for j in range(2,L+1):
        for k in range(2,65):
            p=k+1
            local=(p>5 and n%p!=0 and all(p%d for d in range(2,math.isqrt(p)+1)))
            V[:,j]+=(2*(-1)**j-2*int(local and j%2==1))/dtype(k)**j
    A=np.zeros_like(V)
    A[:,0]=1
    for j in range(1,L+1):
        A[:,j]=(V[:,1:j+1]*A[:,j-1::-1]).sum(axis=1)/j
    P=C@np.array([[math.comb(i,j) for j in range(64)] for i in range(64)],dtype=dtype)
    G=np.stack([np.convolve(x,y)[:L+1] for x,y in zip(A,P)])
    return (G*r**np.arange(L+1))**2

if __name__=='__main__':
    # Small stress cases, then a reproducible independent sample.
    ns=[210,2310,30030,510510,1000000,9699690,10000000,19399380,20000000,33554432,38798760]
    holdout=list(map(int,2*np.random.default_rng(1010).integers(1000000,4000001,24)))
    if len(sys.argv)>1:
        ns=list(map(int,sys.argv[1:]))
        holdout=[]
    o=sieve(max(ns+holdout))
    print('group,n,N,pairs,truth,erase,U,Selberg,reflection,double,order2_truth,order2_erase,fft_max_error')
    for n in ns+holdout:
        H=hist(n,o)
        T=series(n,H,1.5)
        E=T[:,3:].sum(axis=1)
        err=max(abs(calc(n,H,1.5)-E))
        print('holdout' if n in holdout else 'stress',n,2*H[0].sum(),2*H[0,0],*['%.11g'%x for x in [*E,*T[:2,2],err]],sep=',',flush=True)
