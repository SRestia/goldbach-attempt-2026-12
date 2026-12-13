"""Fixed N, unordered edges. Run with D:/anaconda/python.exe -B radial.py."""
import os
for k in ("OMP_NUM_THREADS","NUMBA_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"):
    os.environ[k]="1"
import numpy as np
import math as M
import csv, time, sys
from numba import njit

def primes(n):
    a=np.ones(n+1,bool)
    a[:2]=False
    for p in range(2,M.isqrt(n)+1):
        if a[p]: a[p*p::p]=False
    return np.flatnonzero(a)

def singular(N):
    s=1.320323631693739
    while N%2==0: N//=2
    d=3
    while d*d<=N:
        if N%d==0:
            s*=(d-1)/(d-2)
            while N%d==0: N//=d
        d+=2
    if N>1: s*=(N-1)/(N-2)
    return s

@njit
def segment(a,n,ps,lp,z):
    rem=np.arange(a,a+2*n,2,dtype=np.int64)
    logs=np.zeros((n,12))
    cnt=np.zeros(n,np.int8)
    ok=np.ones(n,np.int8)
    for j in range(1,len(ps)):
        p=ps[j]
        if p*p>a+2*n-2: break
        i0=(-a)%p
        if i0%2==1: i0+=p
        for i in range(i0//2,n,p):
            logs[i,cnt[i]]=lp[j]
            cnt[i]+=1
            v=rem[i]//p
            if p<=z or v%p==0: ok[i]=0
            while v%p==0: v//=p
            rem[i]=v
    for i in range(n):
        v=rem[i]
        if v>1:
            logs[i,cnt[i]]=M.log(v)
            cnt[i]+=1
            if v<=z: ok[i]=0
    return logs,cnt,ok

@njit
def step(t):
    if t<=0: return 0.
    if t>=1: return 1.
    a=M.exp(-1/t)
    return a/(a+M.exp(-1/(1-t)))

@njit
def run(N,ps,block,seed):
    np.random.seed(seed)
    L=M.log(N)
    z=M.exp(.35*L**.8)
    lp=np.log(ps)
    a=.25
    d=.79
    f1=M.expm1(-a)/M.expm1(-d)
    f2=M.expm1(-a/2)/M.expm1(-d/2)
    beta=(d/a)**2*f1*f2**2
    out=np.zeros(25)
    worst=0.
    xs=np.empty(4096)
    sg=np.empty(4096)
    xs[0]=0.
    sg[0]=1.
    for m0 in range(3,N//2,2*block):
        n=min(block,(N//2-m0+1)//2)
        ml,cl,ol=segment(m0,n,ps,lp,z)
        mr,cr,orr=segment(N-m0-2*(n-1),n,ps,lp,z)
        w=np.zeros_like(out)
        for i in range(n):
            j=n-1-i
            m=m0+2*i
            if M.gcd(m,N)!=1: continue
            h=cl[i]
            k=cr[j]
            rough=ol[i]*orr[j]
            aa=L/a
            dd=L/d
            aa*=aa
            dd*=dd
            for l in range(h+k):
                v=(ml[i,l] if l<h else mr[j,l-h])/L
                aa*=-M.expm1(-a*v)
                dd*=-M.expm1(-d*v)
                if rough:
                    for u in range(1<<l):
                        xs[u+(1<<l)]=xs[u]+v
                        sg[u+(1<<l)]=-sg[u]
            wt=step((m/N-5.e-9)*2.e8)**2
            T=(aa-beta*dd)*wt/L**2
            w[0]+=T
            mult=1.
            if h>=2 and k>=2 and rough:
                mult=32. if np.random.randint(32)==0 else 0.
                w[1]+=T
            w[2]+=T*mult**2
            if not rough: continue
            assert h+k<=12
            w[3]+=1
            sign=1-2*((h+k)%2)
            center=(M.log(m)+M.log(N-m))/(2*L)
            H=B=Z=Zshort=mass=0.
            for u in range(1<<(h+k)):
                t=center-xs[u]
                val=sg[u]*t*t/2
                H+=val*step((t+.0006)/.0012)
                B+=val*step((t-.0002)/.0004)
                mass+=abs(val)*step((t+.0006)/.0012)
                Z+=sg[u]*step((t+.0006)/.0012)
                Zshort+=sg[u]*step((t-.0002)/.0004)
            G=M.log(m)*M.log(N-m)/L**2 if h+k==2 else 0.
            worst=max(worst,abs((1+sign)*H-G))
            w[4]+=G
            w[5]+=H
            w[6]+=sign*H
            w[7]+=sign*B
            w[8]+=abs(H)
            w[9]+=mass
            w[10]+=sign*Z
            w[11]+=abs(Z)
            w[12]+=sign*Zshort
            if h+k==3: w[13]+=H
            if h+k==5: w[14]+=H
            if h+k>=7: w[15]+=H
            c=(2*np.random.randint(2) if h==1 else 1)*(2*np.random.randint(2) if k==1 else 1)
            w[16]+=c*G-H
            w[17]+=-H
            w[18]+=mult**2*sign*H
            w[19]+=mult**2*H
            w[20]+=sign*H if h>=2 and k>=2 else 0.
            w[21]+=abs(sign*B)
            w[22]+=abs(Zshort)
            w[23]+=int(h+k==2)
            w[24]+=int(h>=2 and k>=2)
        out+=w
    return out,worst

fields="T Tcc T32 edges G O X Xshort absH raw Xzero absZ XzeroShort k3 k5 k7plus iid U X32 O32 Xcc absB absZS pp cc".split()
def experiment(N):
    ps=primes(M.isqrt(N)+1)
    v,e=run(N,ps,32768,N+20261212)
    scale=2*M.log(N)**2/(N*singular(N))
    values={name:(int(x) if name in ('edges','pp','cc') else x*scale) for name,x in zip(fields,v)}
    assert e<1.e-11
    assert abs(values['O']+values['X']-values['G'])<1.e-9
    assert abs(values['O32']+values['X32']-values['G'])<1.e-9
    return dict(N=N,z=M.exp(.35*M.log(N)**.8),**values,err=e)

if __name__=="__main__":
    samples=[2**k for k in range(16,30)]+[10**6,10**7,10**8,10**9,510510,9699690,223092870,446185740,2**30]
    with open("radial.csv","w",newline="") as fp:
        writer=csv.DictWriter(fp,fieldnames=["N","z"]+fields+["err"])
        writer.writeheader()
        for N in samples:
            t=time.monotonic()
            row=experiment(N)
            writer.writerow(row)
            fp.flush()
            print(N,*(round(row[f],6) for f in "T T32 G O X Xshort Xzero XzeroShort k3 k5".split()),round(time.monotonic()-t,2),flush=True)
