"""D4_3 finite diagnostics. Run with D:/anaconda/python.exe -B test_d43.py"""
import os
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from math import isqrt,log,exp

def experiment(N):
    rng=np.random.default_rng(N+43)
    L=log(N)
    z=int(exp(.35*L**.8))
    y=int(exp(L/log(L)**2))
    h=.02
    P=np.ones(N+1,bool)
    P[:2]=False
    for p in range(2,isqrt(N)+1):
        if P[p]:
            P[p*p::p]=False
    primes=np.flatnonzero(P).astype(np.int32)
    mu=np.ones(N+1,np.int8)
    mu[0]=0
    ry=np.ones_like(P)
    rz=np.ones_like(P)
    for p in primes:
        p=int(p)
        if p>isqrt(N): break
        mu[p::p]*=-1
        mu[p*p::p*p]=0
        if p<=y: ry[p::p]=False
        if p<=z: rz[p::p]=False
    # Each n has at most one prime divisor larger than sqrt(N).
    for b in range(1,isqrt(N)+1):
        large=primes[np.searchsorted(primes,isqrt(N)+1):np.searchsorted(primes,N//b+1)]
        mu[b*large]*=-1
    assert (mu[primes]==-1).all() and (mu[primes[primes<=isqrt(N)]**2]==0).all()
    print("N z y",N,z,y)
    # k dominant, c=d, x=b, y_i=s_i. Include k squarefree in this finite sample.
    coin=rng.choice(np.array([-1,1],np.int8),size=N+1)
    for c in (1,37):
        lo,hi=(31,127) if c==1 else (80,min(950,isqrt((N-1)//2)))
        forms=[a for a in range(lo,hi+1) if ry[a] and mu[a] and N%a!=0
               and np.gcd(a,N*c)==1]
        data=[]
        for a in forms:
            for ap in forms:
                if ap<=a or (ap-a)%c: continue
                x=np.arange(ap+(N*pow(a,-1,c)-ap)%c,(N-1)//(2*ap)+1,c)
                x=x[ry[x]]
                s,t=(N-a*x)//c,(N-ap*x)//c
                keep=rz[s]&rz[t]&(mu[s]!=0)&(mu[t]!=0)
                s,t=s[keep],t[keep]
                if not len(s): continue
                def span(v):
                    partial=v.cumsum()
                    return max(0,partial.max())-min(0,partial.min())
                w=c/ap
                data.append([w*len(s),w*span(mu[s]*mu[t]),w*span(coin[s]*coin[t]),
                             w*4*((mu[s]>0)&(mu[t]>0)).sum(),len(s)])
        sums=np.sum(data,axis=0)
        print("kernel c pairs points mu random selberg/mass",c,len(data),int(sums[4]),sums[1:4]/sums[0])
    # Test the exact coloured rough blocks on all primes m<N/2.
    m=primes[primes<N//2]
    m=m[rz[N-m] & (mu[N-m]!=0)]
    r=N-m
    cut=isqrt(N)
    sign=np.ones((2,len(r)),np.int8)
    residual=r.copy()
    signs=rng.choice(np.array([-1,1],np.int8),size=(2,N+1))
    signs[:,1]=1
    paired=primes[(primes<N//2)&P[N-primes]]
    signs[0,N-paired]=-signs[0,paired]
    if P[N//2]: signs[0,N//2]=-1
    logs=np.log(r.astype(float))
    # j>0 by indexing divisors of r through a lookup of the source primes
    idx=np.full(N+1,-1,np.int32)
    idx[r]=np.arange(len(r))
    H=np.zeros((cut.bit_length(),len(r)))
    H[0]=.5
    for d in range(z+1,cut+1):
        if not rz[d] or not mu[d]: continue
        ids=idx[((N//2)//d+1)*d:N:d]
        ids=ids[ids>=0]
        if P[d]:
            residual[ids]//=d
            sign[:,ids]*=signs[:,d,None]
        v=.5-log(d)/logs[ids]
        u=v/h-1
        mid=(u>0)&(u<1)
        rho=(u>=1).astype(float)
        rho[mid]=1/(1+np.exp(np.clip(1/u[mid]-1/(1-u[mid]),-700,700)))
        H[d.bit_length()-1,ids]=mu[d]*v*rho
    assert np.all((residual==1)|P[residual])
    sign*=signs[:,residual]
    S=2*.6601618158468696
    for p in primes[(primes>2)&(N%primes==0)]:
        S*= (p-1)/(p-2)
    M=S*N/(2*L)
    w=np.log(m.astype(float))
    mu0=mu[r]
    print("D/M true,U,ind",np.abs(H@(w*mu0)).sum()/M,
          *(np.abs(H@(w*(1+signs[i,m])*(1-(1+sign[i])*(1-mu0)))).sum()/M for i in (0,1)))
    print("GP counts",len(paired),*(( (signs[i,paired]>0)&(signs[i,N-paired]>0)).sum() for i in (0,1)))

for n in (2000000,8000000,20000000):
    experiment(n)
