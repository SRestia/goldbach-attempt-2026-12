"""GA1R. Run with -B, OMP_NUM_THREADS=1. No saved compilation cache."""
import os
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
from numba import njit, types
from numba.extending import intrinsic
import math, time, sys

C2=0.6601618158468696
def buch(k):
    u=np.arange(9*k+1)/k
    a=np.zeros_like(u)
    a[k:2*k+1]=1/u[k:2*k+1]
    for i in range(2,9):
        s=(i-1)*k
        a[i*k+1:(i+1)*k+1]=(i*a[i*k]+np.cumsum(a[s:s+k]+a[s+1:s+k+1])/(2*k))/u[i*k+1:(i+1)*k+1]
    return a

@njit
def cost(n,pr,w):
    L=math.log(n)
    A=AA=H=HH=0.
    K=(len(w)-1)//9
    for p in pr:
        if p*p>n: break
        if p<n**.1-1.e-10 or n%p==0: continue
        t=math.log(p)/L
        x=max(K,min(9*K-0.000001,(1/t-1)*K))
        i=int(x)
        b=(w[i]+(x-i)*(w[i+1]-w[i]))/(p*t)
        A+=b
        AA+=b*b
        if t>=.36-1e-14:
            H+=b
            HH+=b*b
    return A*A-AA-H*H+HH

def sieve(mx):
    a=np.zeros(mx//2,np.int32)
    for p in range(math.isqrt(mx)|1,2,-2):
        if any(p%i==0 for i in range(3,math.isqrt(p)+1,2)):continue
        a[p*p//2::p]=p
    pr=2*np.flatnonzero(a[:math.isqrt(mx)//2+1]==0)[1:]+1
    return a,pr
def singular(n,pr):
    v=2*C2
    u=n
    while u%2==0:u//=2
    for p in pr:
        if p*p>u:break
        if u%p==0:
            v*=(p-1)/(p-2)
            while u%p==0:u//=p
    if u>1:v*=(u-1)/(u-2)
    return v
def boundary(n):
    x=int(n**.875)
    return x+int((x+1)**8<=n**7)-int(x**8>n**7)
@intrinsic
def pop(typingctx,x):
    def codegen(context,builder,signature,args):
        return builder.ctpop(args[0])
    return types.uint64(types.uint64),codegen
@njit
def toggle(mask,where,j,mid):
    for i in where:
        mask[j,i>>6]^=np.uint64(1)<<np.uint64(i&63)
        b=mid-1-i
        mask[j+1,b>>6]^=np.uint64(1)<<np.uint64(b&63)
@njit
def scan(ns,pr,where,mid,w):
    # bits i and n/2-1-i correspond to odd m=2i+1 and r=n-m
    masks=np.zeros((4+2*len(pr),mid//64+2),np.uint64)
    for i in range(len(pr)):
        toggle(masks,where[i],0,mid)
        toggle(masks,where[i],2,mid)
        toggle(masks,where[i],4+2*i,mid)
    bad=np.empty(16,np.int64)
    res=np.empty((len(ns),4))
    l=h=0
    for k,n in enumerate(ns):
        while l<len(pr) and pr[l]<n**.1-1e-10:
            toggle(masks,where[l],0,mid)
            l+=1
        while h<len(pr) and pr[h]<n**.36-1e-10:
            toggle(masks,where[h],2,mid)
            h+=1
        S=2*C2
        u=n
        while u%2==0:u//=2
        nb=0
        for i,p in enumerate(pr):
            if p*p>n:break
            if u%p==0:
                if i>=l:
                    bad[nb]=4+2*i
                    nb+=1
                S*=(p-1)/(p-2)
                while u%p==0:u//=p
        if u>1:S*=(u-1)/(u-2)
        lo=(int(n**.875+1e-8)+1)//2
        hi=n//2-lo
        delta=mid-n//2
        sh=delta&63
        total=0
        for j in range(lo//64,(hi-1)//64+1):
            r=j+(delta>>6)
            a=masks[0,j]
            b=masks[1,r]
            c=masks[1,r+1]
            for t in range(nb):
                d=bad[t]
                a &= ~masks[d,j]
                b &= ~masks[d+1,r]
                c &= ~masks[d+1,r+1]
            f=masks[3,r]
            if sh:
                b=(b>>sh)|(c<<(64-sh))
                f=(f>>sh)|(masks[3,r+1]<<(64-sh))
            z=a & b & ~(masks[2,j]&f)
            if j==lo//64: z &= np.uint64(0xffffffffffffffff)<<(lo&63)
            if j==(hi-1)//64 and hi&63: z &= (np.uint64(1)<<(hi&63))-np.uint64(1)
            total+=int(pop(z))
        B=n*S/math.log(n)**2
        K=cost(n,pr,w)
        res[k,0]=total/B-K
        res[k,1]=total
        res[k,2]=B
        res[k,3]=K
    return res
def blocks(ns,w):
    from numba.typed import List
    mx=int(ns[-1])
    a,pr=sieve(mx)
    # Build disjoint bit lists in linear space
    idx=np.argsort(a,kind='stable').astype(np.int32)
    counts=np.bincount(a,minlength=int(pr[-1]+1)).cumsum()
    loc=List([idx[counts[p-1]:counts[p]] for p in pr])
    r=scan(ns,pr,loc,((mx+127)//128)*64,w)
    j=np.argmin(r[:,0])
    print('block',ns[0],ns[-1],len(ns),'pass',sum(r[:,0]>=-.3),'min',ns[j],r[j],'max',ns[r[:,0].argmax()],r[:,0].max(),flush=True)
    for k in [0,j,len(ns)//3,len(ns)-1]:
        n=int(ns[k])
        v=direct(n,a,pr,w)
        assert abs(v[0]-r[k,0])<1.e-7 and v[1]==r[k,1],(n,v,r[k])
    return ns[j]
def direct(n,a,pr,w,controls=False):
    lo=(boundary(n)+1)//2
    m=a[lo:n//2-lo]
    ok=(m>=n**.1-1e-10)&(n%np.maximum(1,m)!=0)
    H=(m>=n**.36-1e-10)
    good=ok&ok[::-1]&~(H&H[::-1])
    total=good.sum()
    K=cost(n,pr,w)
    B=n*singular(n,pr)/math.log(n)**2
    if controls:
        P=m==0
        R=P|(m>=n**.1-1e-10)
        pair=lambda x:int((x&x[::-1]).sum())
        rng=np.random.default_rng(20261212+n)
        half=P&(rng.integers(2,size=len(m),dtype=np.int8)==1)
        U=half.copy()
        z=P&P[::-1]
        U[z]=False
        i=np.flatnonzero(z[:len(z)//2])
        U[np.where(rng.integers(2,size=len(i)),i,len(z)-1-i)]=True
        # Liouville for the odd integers, 1 is the base case
        li=liouville(a)
        ls=li[lo:n//2-lo]
        plus=(ls==1)&good
        refl=good&(ls!=ls[::-1])
        E=pair(R&~P)-pair(H)-total
        print(f'{n} {B:.6f} {K:.9f} {total} {total/B-K:.9f} {E} {pair(H)} {pair(P)} {4*pair(U)} {4*pair(half)} {4*pair(plus)/B-K:.6f} {2*refl.sum()/B-K:.6f} {pair(R)/B:.6f} {(R&P[::-1]).sum()/B:.6f} {2*plus.sum()/B-K:.6f}',flush=True)
    return total/B-K,total
@njit
def liouville(a):
    w=np.full(len(a),-1,np.int8)
    w[0]=1
    for i in range(1,len(a)):
        if a[i]:w[i]=-w[(2*i+1)//a[i]//2]
    return w
if __name__=='__main__':
    t=time.time()
    w=buch(100000)
    print('N B K D X E HH PP U independent plusBoth reflOnce RR/B PR/B plusOnce')
    for k in [20,22,24]:
        n=2**k
        direct(n,*sieve(n),w,True)
    for k in range(16,24):
        step=2 if k<=20 else 2**(2*k-38)
        ns=np.arange(2**k,2**(k+1),step,dtype=np.int64)
        n=int(blocks(ns,w))
        direct(n,*sieve(n),buch(300000),True)
        print('time',time.time()-t,flush=True)
