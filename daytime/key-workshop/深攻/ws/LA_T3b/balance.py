"""Exact groupwise constraints using interpolation in log weights."""
import math as M
import numpy as np
from collections import defaultdict
from radial import singular

def check(N,bins=16):
    L=M.log(N)
    z=M.exp(.35*L**.8)
    # least odd divisor, index n//2
    f=np.zeros(N//2,np.int32)
    for p in range(M.isqrt(N)|1,2,-2):
        f[p*p//2::p]=p
    m=np.arange(3,N//2,2,dtype=np.int32)
    p=f[m//2]
    u=f[(N-m)//2]
    idx=(p>N**.26)&(u>z)&(u<N**.43)
    m,p,u=m[idx],p[idx],u[idx]
    q=m//p;v=(N-m)//u
    good=(f[q//2]==0)&(f[v//2]==0)&(q>p)&(v>u)&(v>N**.49)
    by=defaultdict(lambda:[[],[]])
    for a,b,c,d,x in zip(*(arr[good].tolist() for arr in [p,q,u,v,m])):
        key=tuple(int(bins*M.log(t)/L) for t in (a,b,x,c,d,N-x))
        w=M.log(x)*M.log(c)
        y=sum(M.log(t) for t in (a,b) if .33<M.log(t)/L<=.43)*M.log(c)
        by[key][int(y>0)].append((w,y,x))
    total=0.; used=0; worst=0.
    # Two inactive rows of opposite sides bracket an active row.
    # Each selected triple keeps both the cell count and total T*D fixed.
    for neg,pos in by.values():
        neg.sort()
        pos.sort(key=lambda r:-r[1])
        l=0; r=len(neg)-1
        for w,y,x in pos:
            if l>=r: break
            a=neg[l][0]; b=neg[r][0]
            if a+1.e-9<w<b-1.e-9:
                t=(b-w)/(b-a)
                worst=max(worst,abs(w-t*a-(1-t)*b))
                l+=1; r-=1; total+=y; used+=1
    print(N,'bins',bins,'edges',int(good.sum()),'cells',len(by),'triples',used,
          'gain',2*total/(N*singular(N)),'residual',worst,flush=True)
for k in (22,23,24): check(2**k)
check(2**24,64)
