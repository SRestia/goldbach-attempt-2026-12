"""Run from R2W08, python -B scan.py. All indices in a encode odd 2i+1."""
import os
for s in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS'):
    os.environ[s]='1'
import numpy as np
from numba import njit
from math import isqrt,comb
import csv,random,time
def primes(y):
    a=np.ones(y+1,bool)
    a[:2]=False
    for p in range(2,isqrt(y)+1):
        if a[p]: a[p*p::p]=False
    return np.flatnonzero(a).astype(np.int64)
@njit
def table(a,n,fac):
    # Mark non-units with bit 4. Each orbit contributes one of each orientation.
    for p in fac:
        for i in range(p//2,n//2,p):a[i]|=16
    h=np.zeros((12,12),np.int64)
    for i in range(1,n//4):
        x=a[i]
        if x<16: h[x,a[n//2-1-i]]+=1
    for p in fac:
        for i in range(p//2,n//2,p):a[i]&=15
    return h+h.T
def factors(n,P):
    fs=[]
    for p in P:
        if p*p>n:break
        if n%p==0:
            fs.append(int(p))
            while n%p==0:n//=p
    if n>1: fs.append(int(n))
    return fs
def stream(ns):
    ns=sorted(set(ns))
    ps=primes(isqrt(ns[-1]))
    a=np.zeros(ns[-1]//2,np.uint8)
    i=1
    for n in ns:
        while i<len(ps) and ps[i]**2<=n:
            p=ps[i]
            a[p//2::p]+=1
            i+=1
        fs=factors(n,ps)
        h=table(a,n,np.array(fs[1:],np.int64))
        assert h.sum()==nprod(n,fs)-2
        yield n,h,ps[:i][n%ps[:i]!=0],fs
def nprod(n,fs):
    for p in fs:n=n//p*(p-1)
    return n
C=np.array([[comb(x,i)*(-1.3)**i for i in range(12)] for x in range(12)])
H=340
@njit
def calc(h,p,C=C,H=H):
    # D(-1.3u,-1.3v). h may be signed with true margins.
    mom=C.T@(h.astype(np.float64)/h.sum())@C
    d=np.zeros((H+1,H+1))
    t=np.zeros(H+1)
    t[0]=1.
    for prime in p:
        for j in range(1,H+1): t[j]+=t[j-1]*(1.3/prime)
    length=1
    for i in range(1,12):
        if mom[i,0]!=0:length=i+1
    for s in range(H+1):
        b=1.
        for j in range(s+1):
            k=s-j
            for i in range(min(length,H-s+1)):
                for l in range(min(length,H-s-i+1)):
                    d[j+i,k+l]+=t[s]*b*mom[i,l]
            b=b*(s-j)/(j+1)
    best=np.zeros(6)
    for j in range(1,H//2+1):
        for k in range(j,H-j+1):
            d[j,k]-=d[j,0]*d[0,k]
            z=abs(d[j,k])
            for m in range(0,6,3):
                if (j>1 or m==0) and z>best[m]:
                    best[m]=z
                    best[m+1]=j
                    best[m+2]=k
    return best,d[2,7],d[1,3],d[2,2]
def samples():
    s=set(range(10000,70002,2))
    for k in range(14,27):
        s.update(2**k+2*j for j in range(-48,49))
    for k in range(1,196):
        s.add(k*510510)
        if k in (1,2,5,10,19,20,50,100,190,195):
            s.update(k*510510+2*j for j in range(-8,9))
    rnd=random.Random(83196)
    for m,count in ((10**5,2500),(10**6,2000),(10**7,1000),(10**8,300)):
        s.update(rnd.randrange(m//10,m//2)*2 for _ in range(count))
        s.update(m-2*j for j in range(40))
    for m in (10**6,10**7,10**8):
        s.add(m+2 if m!=10**8 else m)
    return s
if __name__=='__main__':
    start=time.time()
    with open('scan.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow('n primes N pairs B i j inner r s q27 q13 q22'.split())
        for index,(n,h,p,fs) in enumerate(stream(samples())):
            b,q,l,z=calc(h,p)
            w.writerow([n,'*'.join(map(str,fs)),h.sum(),h[0,0],*b,q,l,z])
            if index%5000==0 or n in (16384,1000000,10000000,100000000):
                print(index,n,b,q,time.time()-start,flush=True)
                f.flush()
