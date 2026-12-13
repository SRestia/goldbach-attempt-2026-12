"""D:/anaconda/python.exe -B rx2.py. Integer convolution and interval tests."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
if os.name=='nt':
    dll=os.add_dll_directory('D:/anaconda/Library/bin')
import numpy as np
import gmpy2 as gm
from math import isqrt,log
import csv
gm.get_context().precision=128
lo,hi=2**16,2**23
prime=np.ones(hi//2,bool) # odd 2i+1
prime[0]=False
for i in range(1,isqrt(hi)//2+1):
    p=2*i+1
    if prime[i]: prime[p*p//2::p]=False
pr=(2*np.flatnonzero(prime)+1).tolist()
omega=np.zeros(len(prime),np.int8)
for p in pr:
    d=p
    while d<hi:
        omega[d//2::d]+=1
        d*=p
assert np.array_equal(prime,omega==1)
sign=1-2*(omega%2)
def weights(n):
    w=np.full(len(prime),2,np.int8)
    r=np.ones_like(prime)
    for p in pr:
        if p**3>=n: break
        if p**6<n: r[p//2::p]=False
        if p**8>=n:
            d=p
            while d<hi:
                w[d//2::d]-=1
                d*=p
    for p in pr:
        if p**8>=n: break
        w[p//2::p]=0
    return prime,w*sign,r*sign,(omega==3)&(w==1)

def left(m): # N=2m
    return (int(gm.iroot((2*m)**7,8)[0])+1)//2

def mul(a,b,k,count,offset):
    # extract coefficients k,...,k+count-1. 0 <= b+offset <= 10.
    def pack(x):
        return gm.mpz.from_bytes(x.astype('<u4').tobytes(),'little')
    z=pack(a)*pack(b+offset)
    out=np.frombuffer((z>>(32*k)).to_bytes(4*(len(a)+len(b)-k),'little'),'<i4')[:count].copy()
    pref=np.empty(len(a)+1,np.int32)
    pref[0]=0
    np.cumsum(a,dtype=np.int32,out=pref[1:])
    idx=np.arange(k+1,k+1+count,dtype=np.int32)
    return out-offset*(pref[np.minimum(len(a),idx)]-pref[np.maximum(0,idx-len(b))])

def scan():
    cuts=sorted({lo//2,hi//2}|{p**e//2+1 for p in pr[:60] for e in (3,6,8) if lo<p**e<hi})
    out=np.zeros(hi//2,np.int32)
    for a,b in zip(cuts,cuts[1:]):
        p,u,v,j=weights(2*a)
        l=left(a)
        h=b-1-l
        k=a-1-2*l
        def full(x,y,t):
            return mul(x[l:h],y[l:h],k,b-a,t)
        out[a:b]=full(p,u,5)-full(j,v,1)
        assert 2*left(b-1)<a-1
        for f in range(a,b,25000):
            g=min(b,f+25000)
            d=left(f)
            if d>l:
                def edge(x,y,t):
                    return mul(x[l:d],y[f-d:g-1-l],d-l-1,g-f,t)
                out[f:g]-=edge(p,u,5)+edge(j,-v,1)
                # reverse orientation, move the shift to the short factor
                out[f:g]-=mul(p[f-d:g-1-l],u[l:d],d-l-1,g-f,5)
                out[f:g]+=mul(j[f-d:g-1-l],v[l:d],d-l-1,g-f,1)
            for i in range(d,left(g-1)):
                start=max(f,(int(gm.iroot((2*i+1)**8,7)[0])+2)//2)
                sl=slice(start-1-i,g-1-i)
                z=out[start:g]
                if p[i]: z-=u[sl]
                if j[i]: z+=v[sl]
                if u[i]: z-=u[i]*p[sl]
                if v[i]: z+=v[i]*j[sl]
        print('through',2*b-2,flush=True)
    return out

if __name__=='__main__':
    ans=scan()
    np.save('signed.npy',ans[lo//2:])
