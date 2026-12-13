"""Run from this directory with D:/anaconda/python.exe -B check.py"""
import os
for key in ["OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMBA_NUM_THREADS"]:
    os.environ[key]="1"
import math
import numpy as np
from numba import njit

@njit
def sieve(n):
    mu=np.ones(n+1,np.int8)
    mu[0]=0
    prime=np.ones(n+1,np.bool_)
    prime[:2]=False
    lam=np.zeros(n+1)
    for p in range(2,n+1):
        if prime[p]:
            for t in range(2*p,n+1,p):
                prime[t]=False
            for t in range(p,n+1,p):
                mu[t]=-mu[t]
            for t in range(p*p,n+1,p*p):
                mu[t]=0
            t=p
            while t<=n:
                lam[t]=math.log(p)
                t*=p
    return mu,prime,lam

@njit
def divisor_list(mu):
    n=len(mu)-1
    pos=np.zeros(n+2,np.int64)
    for d in range(1,n+1):
        if mu[d]:
            for a in range(d,n+1,d):
                pos[a+1]+=1
    for i in range(1,n+2):
        pos[i]+=pos[i-1]
    v=np.empty(pos[-1],np.int32)
    tmp=pos.copy()
    for d in range(1,n+1):
        if mu[d]:
            for a in range(d,n+1,d):
                v[tmp[a]]=d
                tmp[a]+=1
    return pos,v

@njit
def addpowers(n,D,primes,start,d,w,H,gridK):
    t=math.log2(d)*H
    i=int(t)
    gridK[i]+=w*(1-(t-i))
    gridK[i+1]+=w*(t-i)
    total=abs(w)
    for r in range(start,len(primes)):
        p=primes[r]
        if p*p>D//d: break
        c=p-1 if n%p==0 else -1
        a=p*p
        j=2
        while a<=D//d:
            total+=addpowers(n,D,primes,r+1,d*a,w*c*(j-1)/a,H,gridK)
            if a>D//d//p: break
            a*=p
            j+=1
    return total

# Add coefficient w at log2(d)=t to the first difference of the smoothed prefix
@njit
def put(h,t,w):
    j=int(t)
    z=t-j
    weights=((1-z)**2/2, 0.5+z-z*z, z*z/2)
    for i in range(3):
        q=j+i+1
        inc=w*weights[i]-h[1,q]
        t=h[0,q]+inc
        h[1,q]=(t-h[0,q])-inc
        h[0,q]=t

@njit
def paired(n,J,mu,prime,pos,v,lg,uu,z):
    a=np.zeros((2,J+1))
    lost=np.zeros((2,J+1))
    change=np.zeros((2,J+1))
    mixed=np.zeros((2,J+1))
    cc=np.zeros((2,J+1))
    R=M=C=0
    npp=0
    delta=0
    for x in range(2,n//2+1):
        y=n-x
        r=1 if x==y else 2
        kill=prime[x] and prime[y]
        rough=v[pos[x]+1]>z and v[pos[y]+1]>z
        single=prime[x]!=prime[y]
        if rough:
            if kill: R+=r
            elif single: M+=r
            else: C+=r
        dw=r*(uu[x]*uu[y]-1)
        if kill:
            npp+=r
        delta+=dw
        for i in range(pos[x],pos[x+1]):
            b=v[i]
            for l in range(pos[y],pos[y+1]):
                c=v[l]
                t=lg[b]+lg[c]
                s=mu[b]*mu[c]
                put(a,t,r*s)
                if kill:
                    put(lost,t,r*s)
                if rough and not kill:
                    if single: put(mixed,t,r*s)
                    else: put(cc,t,r*s)
                if dw:
                    put(change,t,dw*s)
    assert C>=npp and M>0 and R==npp
    return a[0],lost[0],change[0],npp,delta,(a-lost+(2*npp/M)*mixed-(npp/C)*cc)[0],R,M,C

def grid(lg,w,H,m):
    u=lg*H
    i=u.astype(np.int64)
    z=u-i
    return np.bincount(i,w*(1-z),minlength=m)+np.bincount(i+1,w*z,minlength=m)

@njit
def project(val,J,H):
    b=np.zeros((2,J+1))
    for i in range(len(val)):
        put(b,i/H,val[i])
    return b[0]

def reference(n,J,mu,D,prime,lg,H):
    L=n-3
    j=np.arange(1,n-1)
    b=mu[j]*((n-2)//j-(j==1))
    m=1<<((J*H).bit_length())
    fb=np.fft.rfft(grid(lg[1:n-1],b,H,m))
    k=np.zeros(m)
    mass=addpowers(n,D,np.flatnonzero(prime),0,1,1.,H,k)
    fk=np.fft.rfft(k)
    val=np.fft.irfft(fb*fb*fk,m)[:(J-2)*H]/L
    bound=3/(8*H**2)*np.abs(b).sum()**2/L*mass
    return project(val,J,H),bound,k.sum()

def one(n,H=4096,short=False):
    D=int(n**.6)
    while (D+1)**5<=n**3: D+=1
    while D**5>n**3: D-=1
    if not short: D=n*n
    L=n-3
    J=(n*n*D).bit_length()+2
    mu,prime,lam=sieve(n)
    lg=np.log2(np.arange(n+1).clip(1))
    pos,v=divisor_list(mu)
    rng=np.random.default_rng(n)
    uu=np.ones(n+1,np.int8)
    uu[prime]=2*rng.integers(0,2,int(prime.sum()),dtype=np.int8)
    left=np.flatnonzero((prime & prime[::-1])[:n//2])
    uu[n-left]=2-uu[left]
    if prime[n//2]:
        uu[n//2]=0
    z=int(n**.2)
    while (z+1)**5<=n: z+=1
    while z**5>n: z-=1
    if len(left): z=min(z,int(left[0])-1)
    a,lost,change,npp,delta,hard,R,M,C=paired(n,J,mu,prime,pos,v,lg,uu,z)
    b,err,K=reference(n,J,mu,D,prime,lg,H)
    P=np.cumsum(np.stack((a,(a-lost)*L/(L-npp),(a+change)*L/(L+delta),hard))-b,axis=1)
    B=K*lam[2:n-1].sum()**2/L
    G=np.dot(lam[2:n-1],lam[n-2:1:-1])
    rec=B-math.log(2)**2*(P@(np.arange(J+1)-1))
    assert abs(rec[0]-G)<.001
    assert np.max(abs(P.sum(axis=1)))<.01
    peak=np.max(abs(P),axis=1)
    deep=np.max(abs(P[:,int(.6*math.log2(n))+1:]),axis=1)
    print("z R M C",z,R,M,C,"deep",(deep/n**.8/K).round(5))
    print(n,D,npp,'G B',round(G,2),round(B,2),'peak',peak.round(2),'at',np.argmax(abs(P),axis=1),'err',round(err,4),'K',round(K,4),'ratio',(peak/n**.8/K).round(5),'recon',round(rec[0]-G,6),flush=True)
    return P
if __name__=='__main__':
    for n in [65536,262144,524288,1000000,1048576,1501500,2097152,3003000,4194304]:
        one(n,short=True)
        one(n)
    for n in [1000020,1234590,1999830,2312310,3141600,4000080,5105100,6291456,9699690]:
        one(n)

