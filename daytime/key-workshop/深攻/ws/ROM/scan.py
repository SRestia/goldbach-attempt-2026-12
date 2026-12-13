"""Single-threaded exact ordered joint tables, odd inputs 3..N-3."""
import os
for key in ('OMP','OPENBLAS','MKL','NUMBA','NUMEXPR'):
    os.environ[key+'_NUM_THREADS']='1'
import numpy as np
import math, time, csv
from numba import njit

def params(n):
    assert 10**6 <= n <= 10**10 and not n%2
    d=math.isqrt(n)
    sieve=np.ones(d+1,bool)
    for p in range(2,math.isqrt(d)+1):
        if sieve[p]: sieve[p*p::p]=False
    powers=[]
    bad=[]
    phi=r=n
    for p in range(2,d+1):
        if not sieve[p]: continue
        if r%p==0:
            if p>2: bad.append(p)
            phi-=phi//p
            while r%p==0:r//=p
        if p==2:continue
        b=p
        while b<n:
            powers.append((b,32*((p**4).bit_length()-1)+1))
            b*=p
    if r>1:
        bad.append(r)
        phi-=phi//r
    return np.array(powers,np.int64),np.array(bad,np.int64),phi

@njit
def segment(start,size,powers):
    # odd m=2*(start+j)+1. Lower 5 bits count factors <= sqrt(N).
    acc=np.zeros(size,np.uint16)
    for k in range(len(powers)):
        b=powers[k,0]
        pos=(b//2-start)%b
        val=powers[k,1]
        for j in range(pos,size,b):acc[j]+=val
    # Skip logs. For 2^e <= m < 2^(e+1), full score >=4e-20.
    # With one omitted prime > sqrt(N) >=1000 it is <4(e+1)-39.
    e=0
    j=0
    while j<size:
        while (1<<(e+1))<=2*(start+j)+1:e+=1
        end=min(size,(1<<e)-start)
        for i in range(j,end):
            a=acc[i]
            acc[i]=(a&31)-1+int((a>>5)<4*e-25)
        j=end
    return acc

@njit
def table(n,powers,bad):
    hist=np.zeros((21,21),np.int64)
    block=1<<18
    for start in range(1,n//4,block):
        size=min(block,n//4-start)
        a=segment(start,size,powers)
        b=segment(n//2-start-size,size,powers)
        for p in bad:
            for j in range((p//2-start)%p,size,p):a[j]=21
        for j in range(size):
            x=a[j]
            if x!=21:hist[x,b[size-1-j]]+=1
    return hist+hist.T

def slow(n):
    o=np.zeros(n,np.int16)
    for p in range(3,n,2):
        if o[p]:continue
        b=p
        while b<n:
            o[b::2*b]+=1
            b*=p
    m=np.arange(3,n-1,2)
    m=m[np.gcd(m,n)==1]
    return np.bincount((o[m]-1)*21+o[n-m]-1,minlength=441).reshape(21,21)

if __name__=='__main__':
    centers=sorted(set([10**i for i in range(6,11)]+[2**i for i in (20,22,24,26,28,30,31,32,33)]
        +[9699690*10**i for i in range(4)]+[10**i-2*j for i in (8,9) for j in (1,7,13,27)]
        +[1000002,3999999974,9999999998]))
    with open('tables.csv','w',newline='') as fp:
        out=csv.writer(fp)
        out.writerow(['N','i','j','count'])
        for n in centers:
            t=time.monotonic()
            powers,bad,phi=params(n)
            h=table(n,powers,bad)
            assert h.sum()==phi-2
            if n<=1000002:assert np.array_equal(h,slow(n))
            for i,j in zip(*np.nonzero(h)):out.writerow([n,i,j,h[i,j]])
            fp.flush()
            print(n,h[0,0],round(time.monotonic()-t,2),flush=True)
