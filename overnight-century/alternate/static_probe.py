from math import log,isqrt
import numpy as np
def collect(N):
    mask=np.ones(isqrt(N)+1,dtype=np.bool_)
    mask[:2]=False
    for p in range(2,isqrt(isqrt(N))+1):
        if mask[p]: mask[p*p::p]=False
    primes=np.flatnonzero(mask).tolist()
    bins=[1.,1.,1.,1.,1.,1.,float(N),1.]
    def grow(d,phi,sign,maxp):
        for p in primes[1:]:
            if p>=maxp or d*p*p>N: break
            a=d*p; v=phi*(p-1)
            bins[0]+=sign/v
            bins[1]+=sign/a
            if a<=N**.95: bins[2]+=sign/v
            if a<=N**.8: bins[3]+=sign/v
            if a<=N**.6: bins[4]+=sign/v
            bins[5]+=1.
            bins[6]+=sign*(N//a)
            bins[7]+=sign
            if p>3 and a*9<=N: grow(a,v,-sign,p)
    grow(1,1,-1,N)
    return [round(x*log(N),6) for x in bins[:5]]+[round(x*log(N)/N,6) for x in bins[5:]]
print("N, L*mu/phi, L*mu/d, L*mu/phi to .95 .8 .6, count*L/N, even+odd floor sum/L-scale, sign count*L/N")
for a in range(3,9):
    N=10**a
    print(N,collect(N),flush=True)

