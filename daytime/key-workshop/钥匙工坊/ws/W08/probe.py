"""W08. Run with OMP_NUM_THREADS=1 and python -B probe.py.
All bounds after the sieve use integers or fractions. No files written.
"""
from math import comb, isqrt
from fractions import Fraction as F
import numpy as np
from random import Random

R, rho = F(13,10),F(29,20)
S = 10**180
def primes(x):
    a=np.ones(x+1,bool)
    a[:2]=False
    for p in range(2,isqrt(x)+1):
        if a[p]: a[p*p::p]=False
    return [int(p) for p in np.flatnonzero(a)]

def sample(n):
    y=isqrt(n)
    a=np.zeros(n,np.int8)
    b=np.ones(n,bool)
    b[:2]=False
    b[-1]=False
    P=[]
    rest=n
    for p in primes(y):
        if rest%p==0:
            b[::p]=False
            while rest%p==0:rest//=p
        else:
            a[::p]+=1
            P.append(p)
    if rest>1:b[::rest]=False
    x=a[b]
    L=int(x.max())+1
    hist=np.bincount(x.astype(np.int32)*L+x[::-1],minlength=L*L).reshape(L,L)
    assert (hist==hist.T).all() and L<32 and hist[0,0]%2==0
    return hist.tolist(),P

def control(H,n,pairfree):
    # Only X=0 is thinned. For a zero-zero orbit there are two distinct primes.
    rng=Random(n)
    K=[row[:] for row in H]
    K[0][0]=0 if pairfree else 8*sum(rng.randrange(4)==0 for _ in range(H[0][0]//2))
    for j in range(1,len(H)):
        K[j][0]=K[0][j]=2*sum(rng.getrandbits(1) for _ in range(H[0][j]))
    # Restore both marginals using row/column 1. This is a signed correction.
    diff=[sum(a)-sum(b) for a,b in zip(H,K)]
    for i,d in enumerate(diff):
        K[i][1]+=d
        K[1][i]+=d
    K[1][1]-=sum(diff)
    assert list(map(sum,K))==list(map(sum,H))
    return K

def moments(H):
    L=len(H)
    B=[[comb(x,i) for i in range(L)] for x in range(L)]
    return [(i,j,c) for i in range(L) for j in range(L)
            if (c:=sum(B[x][i]*B[y][j]*H[x][y] for x in range(i,L) for y in range(j,L)))]

def invbounds(P,D):
    lo=[S]+[0]*D
    hi=lo[:]
    for p in P:
        for j in range(1,D+1):
            lo[j]+=lo[j-1]//p
            hi[j]+=(hi[j-1]+p-1)//p
    return lo,hi

def certify(H,P,Ks):
    N=sum(map(sum,H))
    def prod(t):
        v=F(1)
        for p in P:v*=1+t/p
        return v
    g=F(sum(H[0]),N)/prod(F(-1))
    M=[sum(r) for r in H]
    A=sum(m*(1+rho)**i for i,m in enumerate(M))/N
    tail=max(sum(abs(c)*(1+rho)**(i+j) for i,row in enumerate(K)
                 for j,c in enumerate(row))/N for K in Ks)/prod(-2*rho)+(A/prod(-rho))**2
    D=0
    while tail>F(1,10000):
        D+=1
        tail*=R/rho
    lo,hi=invbounds(P,D)
    # h_l=[t^l]1/P(-t); signs are constant on each total degree.
    # Factor (-1)^(j+k) out of the difference, keep both endpoints.
    def bounds(pos,neg):
        return (sum(w*lo[a] for a,w in pos)-sum(w*hi[a] for a,w in neg),
                sum(w*hi[a] for a,w in pos)-sum(w*lo[a] for a,w in neg))
    mom=moments(H)
    def cell(j,k,entries):
        pos,neg=[],[]
        for i,l,c in entries:
            if i<=j and l<=k:
                if (i+l)%2:c=-c
                (pos if c>0 else neg).append((j+k-i-l,abs(c)*comb(j+k-i-l,j-i)))
        return bounds(pos,neg)
    f=[cell(j,0,mom) for j in range(D+1)]
    def check(K):
        ent=moments(K)
        best=F(0); peak=None; upper=tail
        for d in range(2,D):
            low=high=0
            for j in range(1,d//2+1):
                k=d-j
                a,b=cell(j,k,ent)
                vals=[u*v for u in f[j] for v in f[k]]
                x=a*N*S-max(vals)
                y=b*N*S-min(vals)
                if max(x,-y)>low:
                    low=max(x,-y); peak_d=(j,k)
                high=max(high,-x,y)
            scale=R**d/(N*S)**2
            if low*scale>best:
                best=low*scale;peak=peak_d
            upper=max(upper,high*scale)
        assert upper-best<F(1,10**10)
        return (float(best),float(upper),peak)
    return float(g),D,[check(K) for K in Ks]

if __name__=='__main__':
    for n in [10000,100000,1000000,1000002,1021020,10000000,10000002,100000000]:
        H,P=sample(n)
        Ks=[H,control(H,n,True),control(H,n,False)]
        if n in (10**6,10**7,10**8):
            h=[1,-2,1]+[0]*(len(H)-3)
            T=[[c-H[0][0]*h[i]*h[j] for j,c in enumerate(row)] for i,row in enumerate(H)]
            assert min(map(min,T))>=0 and T[0][0]==0
            for row,t in zip(H,T):
                assert sum(row)==sum(t)
                assert sum(i*(a-b) for i,(a,b) in enumerate(zip(row,t)))==0
            Ks.append(T)
        if n==10**6:
            h=[0,1,-1]+[0]*(len(H)-3)
            T=[[c+25000*h[i]*h[j] for j,c in enumerate(row)] for i,row in enumerate(H)]
            assert min(map(min,T))>=0 and H[0]==T[0] and list(map(sum,H))==list(map(sum,T))
            Ks.append(T)
        print(n, sum(map(sum,H)), H[0][0], certify(H,P,Ks), flush=True)

