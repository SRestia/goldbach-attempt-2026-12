"""Single common arrays. Run D:/anaconda/python.exe -B mc.py in this folder."""
import os
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
import math
import numpy as np
from scipy.fft import rfft, irfft
from functools import partial
print=partial(print,flush=True)
a,d=.25,.79
ratio=lambda x:math.expm1(-a*x)/math.expm1(-d*x)
beta=(d/a)**2*ratio(1)*ratio(.5)**2
S=1.3203236316937392

def conv(x):
    y=rfft(x,2*len(x),workers=1)
    y*=y
    return irfft(y,workers=1,overwrite_x=True)[:len(x)+1].copy()

def stats(x,n,base):
    y=x[n//2:3*n//2+1:2].copy()
    y[n//4]=0
    return np.round(np.array([x[n],x[n+2],x[n+4],np.max(abs(y)),np.sqrt(y@y/(len(y)-1)),x[2*n]])/base,7)

def run(n):
    print('N',n,'seed',n+1129)
    rng=np.random.default_rng(n+1129)
    L=math.log(n)
    b=2*n
    z=math.exp(.35*L**.8)
    prime=np.ones(b,bool)
    prime[:2]=False
    for p in range(2,math.isqrt(b)+1):
        if prime[p]:prime[p*p::p]=False
    ps=np.flatnonzero(prime)
    w=np.zeros(b)
    w[ps]=np.log(ps)
    ix=ps[ps<n//2]
    ix=ix[prime[n-ix]]
    print('unordered',len(ix),'z',z)
    col=rng.integers(2,size=b,dtype=np.int8)*2-1
    anti=col.copy()
    anti[n-ix]=-anti[ix]
    v=np.zeros(b,np.int8)
    v[ix]=anti[ix]
    v[n-ix]=-v[ix]
    gold=conv(w)
    base=gold[n]
    print('base(G)',base,stats(gold,n,base))
    for tag,c in [('half',col),('U',anti),('V',v)]:
        wt=w*(1+c)
        r=conv(wt)
        for k in (n,n+2,n+4,2*n):
            assert abs(r[k]-wt[1:k]@wt[k-1:0:-1])<1e-5
        print('G',tag,'target_ratio',round(r[n]/base,7),'delta',stats(r-gold,n,base))
    del gold,r,wt,v,w
    # Large primes occur to first power. Start their slices after the small primes.
    chi=np.ones(b,np.int8)
    rand=chi.copy()
    rough=np.ones(b,bool)
    rough[0]=False
    om=np.zeros(b,np.uint8)
    xa=np.full(b,L/a)
    xd=np.full(b,L/d)
    cutoff=math.isqrt(b)
    for p in ps[ps<=cutoff].tolist():
        if p<=z:rough[p::p]=False
        om[p::p]+=1
        xa[p::p]*=-math.expm1(-a*math.log(p)/L)
        xd[p::p]*=-math.expm1(-d*math.log(p)/L)
        h=p
        while h<b:
            chi[h::h]*=anti[p]
            rand[h::h]*=col[p]
            h*=p
    big=ps[ps>cutoff]
    for k in range(1,b//(cutoff+1)+1):
        u=big[:np.searchsorted(big,(b-1)//k,side='right')]
        if not len(u):break
        j=k*u
        om[j]+=1
        chi[j]*=anti[u]
        rand[j]*=col[u]
        xa[j]*=-np.expm1(-a*np.log(u)/L)
        xd[j]*=-np.expm1(-d*np.log(u)/L)
    chi[0]=rand[0]=0
    assert np.all(chi[ps]==anti[ps])
    for p in (2,3,5,7,11):
        assert np.array_equal(chi[p::p],chi[p]*chi[1:(b-1)//p+1])
    for tag,c in [('chi',chi),('ind',rand),('roughchi',chi*rough),('roughind',rand*rough)]:
        r=conv(c)
        assert np.max(np.abs(r-np.rint(r)))<1e-5
        print(tag,'/2K',stats(r,n,2*len(ix)))
    del r,rough,chi,rand,col,anti
    xa[::2]=xd[::2]=0
    xa[1]=xd[1]=0
    # W fixed symmetric, identically 1 at retained points.
    ii=np.arange(3,n//2,2)
    ii=ii[(om[ii]>=2)&(om[n-ii]>=2)]
    q=2**math.floor(math.log2(n/(L**2*math.log(L))))
    print('S2 q,edges,beta',q,len(ii),beta)
    def comb(c):
        T=0
        low=0
        for coeff,x in [(1,xa),(-beta,xd)]:
            y=x*c
            e=y[:n].reshape(-1,q).sum(axis=0)[1::2]
            low+=coeff*q/n*(e@e[::-1])
            T+=coeff*conv(y)
            assert abs(y[1:n]@y[n-1:0:-1]-conv(y[:n])[n])<1e-5
        return T,low
    tr,lo=comb(1.)
    print('true T,H',tr[n]/(n*S),(tr[n]-lo)/(n*S))
    for mode in ['sync','indep']:
        c=np.ones(b,np.int8)
        c[ii]=16*(rng.random(len(ii))<1/16)
        c[n-ii]=c[ii] if mode=='sync' else 16*(rng.random(len(ii))<1/16)
        assert np.all(c[ps]==1)
        f,low=comb(c)
        print(mode,'T,H',f[n]/(n*S),(f[n]-low)/(n*S),'delta',stats(f-tr,n,n*S))
        # exact nearby unit-restricted sums, recompute L for each center by factoring
        for h in [2,4,6,8]:
            m=n+h
            assert m/math.exp(3*math.log(math.log(m))**2)<1
            j=np.arange(3,m//2,2)
            j=j[np.gcd(j,m)==1]
            def get(x):
                s=np.zeros(len(x))
                for t,k0 in [(a,1.),(d,-beta)]:
                    g=math.log(m)/t
                    y=np.full(m,g)
                    for p in ps[ps<=cutoff].tolist():
                        y[p::p]*=-math.expm1(-math.log(p)/g)
                    for k in range(1,m//(cutoff+1)+1):
                        pp=big[:np.searchsorted(big,(m-1)//k,side='right')]
                        y[pp*k]*=-np.expm1(-np.log(pp)/g)
                    s+=k0*y[x]*y[m-x]
                return s
            if mode=='sync':
                s=get(j)
                print('exact nearby delta/(m*S0)',h,2*(s@(c[j]*c[m-j].astype(float)-1))/(m*S))
for e in [18,20,22]:
    run(2**e)
