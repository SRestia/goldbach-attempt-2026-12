"""Signed comparison and common star weights, one draw per model and scale."""
import os
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
import math
from scipy.fft import rfft,irfft

def run(n):
    rng=np.random.default_rng(n+249)
    prime=np.ones(2*n,bool)
    prime[:2]=False
    for p in range(2,math.isqrt(2*n)+1):
        if prime[p]:prime[p*p::p]=False
    w=np.zeros(2*n)
    w[prime]=np.log(np.flatnonzero(prime))
    primes=np.flatnonzero(prime[:n])
    q=primes[primes>n//2]
    target=prime[n-q]
    pe=q[target]
    H=math.ceil(math.log(n)**.125)
    K=math.ceil(math.log2(math.log(n)))
    print('n,H,K,seed',n,H,K,n+249)
    left,right,jj=[],[],[]
    for h in range(1,2*H,2):
        m=n+h-q
        # p=2 is included among possible prime sources
        for k in range(1,int(math.log2(n))+1):
            ind=((m%(1<<k))==0)&prime[m>>k]
            left.append(m[ind]>>k)
            right.append(q[ind])
            jj.append(np.full(sum(ind),k))
    p,r,k=map(np.concatenate,(left,right,jj))
    ok=(k<=K)&(p>2)&(~prime[n-p])&(~prime[n-r])
    cnt=np.bincount(r[ok],minlength=2*n)
    ok&=cnt[r]==1
    pp,rr=p[ok],r[ok]
    hub=np.unique(pp)
    assert len(np.unique(rr))==len(rr) and np.max(pp)<n//2 and np.min(rr)>n//2
    print('edges,used,hubs',len(p),len(rr),len(hub))
    def test(tag,c):
        y=w*c
        g=2*(y[pe]@y[n-pe])/n
        j=(y[p]@y[r])/(n*H)
        # cyclic here would fold large sums back in, so zero out the second half
        y[n:]=0
        f=rfft(y)
        z=irfft(f*f)
        assert abs(z[n]/n-g)<1e-8
        err=0.
        if tag!='true':
            a=z[n//2:3*n//2+1:2]-gold[n//2:3*n//2+1:2]
            a[n//4]=0
            err=np.max(abs(a))/n
        print(tag,'G J Y max',np.round([g,j,g-j,err],7))
        return z
    gold=test('true',1.)
    c=2*rng.integers(0,2,size=2*n,dtype=np.int8)
    test('half',c)
    c[pe]=2-c[n-pe]
    test('U',c)
    for tag,mul in [('cut',2),('boost',8),('indep',8)]:
        c=np.ones(2*n,np.int8)
        c[hub]=mul*(rng.random(len(hub))<1/mul)
        c[rr]=2-c[pp] if tag=='cut' else c[pp] if tag=='boost' else mul*(rng.random(len(rr))<1/mul)
        assert np.all(c[pe]==1) and np.all(c[n-pe]==1)
        test(tag,c)
for e in [18,20,22]:
    run(2**e)
