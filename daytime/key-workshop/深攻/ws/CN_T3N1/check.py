"""Independent finite diagnostics. No file I/O."""
import os
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from math import log, exp, prod, sqrt
N=10**6
L=log(N)
z=int(exp(.35*L**.8))
lp=np.arange(N+1)
mu=np.ones(N+1,dtype=int)
lam=mu.copy()
for p in range(2,N+1):
    if lp[p]!=p: continue
    lp[p::p]=np.minimum(lp[p::p],p)
    mu[p::p]*=-1
    if p*p<=N: mu[p*p::p*p]=0
    j=p
    while j<=N:
        lam[j::j]*=-1
        j*=p
prime=lp==np.arange(N+1)
prime[:2]=False
assert np.all(mu[1:][mu[1:]!=0]==lam[1:][mu[1:]!=0])
pr=np.flatnonzero(prime)
S=2*prod(1-1/(int(p)-1)**2 for p in pr[1:])*4/3
print('N,z,S (truncated at N)',N,z,S)
rho=prod(1-1/int(p) for p in pr if p<=7)
def coin(seed):
    return np.random.default_rng(seed).integers(0,2,N+1)
half,block=coin(28),coin(29)
U=half.copy()*prime
i=np.flatnonzero(prime[:N//2]&prime[N:N//2:-1])
U[N-i]=1-U[i]
U[N//2]=0
assert not (U[1:]*U[N:0:-1]).any()
w=np.log(np.maximum(np.arange(N+1),1))*prime
print('pairs, P',len(i),w[i].sum())
def fibres(a,b,strict):
    mlist=[]
    for q in pr[(pr>a)&(pr<=b)]:
        m=np.arange(N//(2*q)+1,(N-1)//q)
        mlist.append((q,m[(lp[m]>(b if strict else q))&(mu[m]!=0)]))
    m=np.concatenate([t for q,t in mlist])
    r=np.concatenate([q*t for q,t in mlist])
    n=N-r
    assert (lp[r]*m==r).all() and (mu[r]==-mu[m]).all()
    assert len(np.unique(r))==len(r)
    assert not prime[r].any()
    _,k,c=np.unique(m,return_inverse=True,return_counts=True)
    ref=c*S
    def score(v):
        x=np.bincount(k,weights=v)/ref
        return np.average(x*np.log(np.maximum(1e-100,x))-x+1,weights=c)
    true=w[n]
    vals=[true,2*true*half[n],2*true*U[n],(1+lam[n]).astype(float),
          true*(1-mu[m]),(lp[n]>7)*(1-mu[m])/rho,
          2*true*block[m]]
    assert score(true)==score(true*(~prime[r]))
    print(a,b,'strict' if strict else 'exact',len(m),len(c),
          'zero',int((block[m]==0).sum()),'plus',int((mu[m]==1).sum()),
          ' '.join('%.6f'%score(v) for v in vals))
    if a==17 and strict:
        y=(lp[m]==m)&(block[m]==0)
        print('killed with prime m',int(y.sum()),'of',int(prime[m].sum()),
              'prime-m-only d',score(true*np.where(prime[m],2*block[m],1)))
    return r
print('a b rule cells fibres killed plus d(true half U lambda ref HA2 group)')
for a,b in [(17,34),(128,256),(7,95),(100,400)]:
    d= np.setdiff1d(fibres(a,b,False),fibres(a,b,True))
    d=d[prime[N-d]]
    if len(d):
        x=d[0]
        print('lost with prime source',len(d),int(x),int(lp[x]),int(lp[x//lp[x]]),int(N-x))
def gram(K):
    G=K@K.T
    F2=G.trace()
    T=(G*G).sum()
    D=(G.diagonal()**2).sum()
    return F2,T,D,log(float(F2)**2/T)
def merged(A,h=.03):
    out=np.zeros_like(A,dtype=float)
    indices=np.flatnonzero(A)
    for n in indices:
        r=N-int(n)
        divs={1:1}
        j=r
        while j>1:
            p=int(lp[j])
            divs.update({p*d:-v for d,v in divs.items()})
            j//=p
        total=0
        for d,v in divs.items():
            y=.5-log(d)/log(r)
            t=y/h-1
            if t<=0: continue
            weight=1 if t>=1 else 1/(1+exp(min(700,1/t-1/(1-t))))
            total+=v*y*weight
        out[n]=total
    return out
u=np.arange(300,700)
uv=np.outer(u,u)
r=N-uv
assert (uv<N//2).all() and not prime[uv].any()
K=mu[r]*(lp[r]>z)
mask=(K!=0)&(~prime[r])&prime[r//lp[r]]
print('semi cells',mask.sum())
H=merged(np.bincount(uv.ravel(),weights=np.abs(K).ravel(),minlength=N+1))[uv]
print('matrix F2 T diag H2 merged_H2')
rand=2*coin(30)[r]-1
print('rough only',gram((lp[r]>z).astype(np.int64)))
for name,A in [('true',K),('abs',abs(K)),('Rademacher',rand*K),
               ('plus',K*(1+mask*lam[uv])),('minus',K*(1-mask*lam[uv]))]:
    print(name,*gram(A),gram(A*H)[-1])
print('log rank, threshold c=0',log(len(u)),2.8*log(L))
