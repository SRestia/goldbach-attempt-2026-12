"""K01. CPU / numpy. No external data. All intervals are left open, right closed for m."""
import os
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
import math


def sieve(limit):
    prime = np.ones(limit+1, bool)
    prime[:2] = False
    for p in range(2,math.isqrt(limit)+1):
        if prime[p]: prime[p*p::p] = False
    mu = np.ones(limit+1, np.int8)
    mu[0] = 0
    largest = np.zeros(limit+1,np.int32)
    for p in np.flatnonzero(prime[:limit//2+1]):
        p=int(p)
        mu[p::p]*=-1
        if p*p<=limit: mu[p*p::p*p]=0
        largest[p::p]=p
    tail=np.flatnonzero(prime[limit//2+1:])+limit//2+1
    mu[tail]=-1
    largest[tail]=tail
    assert tuple(mu[1:13])==(1,-1,-1,0,-1,1,-1,0,0,1,-1,0)
    return prime,mu,largest

def W(m,d,L,h):
    a=.5*np.log(m)-math.log(d)
    if h==0: return np.maximum(a,0.)
    t=np.clip(a/(h*L)-1,0,1)
    return a*(t**4*(35+t*(-84+t*(70-20*t))))

def shadow(prime,n):
    rng=np.random.default_rng(101+n)
    u=rng.integers(0,2,n+1,dtype=np.int8)*prime[:n+1]
    i=np.flatnonzero(prime[:n//2] & prime[n:n//2:-1])
    u[n-i]=1-u[i]
    u[n//2]=0
    assert not np.any(u*u[::-1])
    return u

def singular(n):
    a=1.320323631693739
    while not n%2: n//=2
    p=3
    while p*p<=n:
        if not n%p:
            a*=(p-1)/(p-2)
            while not n%p: n//=p
        p+=2
    if n>1: a*=(n-1)/(n-2)
    return a

def test(e,extra,prime,mu,largest):
    X=2**e
    n=X+extra
    L=math.log(X)
    M=X/4*singular(n)
    u=shadow(prime,n)
    hs=[0.,.01,.03,.06]
    upper=X//2
    base=np.zeros((upper+1,4))
    m=np.flatnonzero(prime[n-upper:n-X//4][::-1])+X//4+1
    m=m[mu[m]!=0]
    p=n-m
    base[m,0]=np.log(p)/M
    base[m,1]=base[m,0]*2*u[p]
    base[m,2]=base[m,1]*2*u[largest[m]]
    base[m,3]=base[m,0]*(1+mu[m])
    real=np.sum(base[m[prime[m]]]*np.log(m[prime[m]])[:,None],axis=0)
    assert np.all(real[2:]==0)
    A=np.zeros((len(hs),4))
    B=np.zeros((len(hs),e,4))
    ab=np.zeros_like(A)
    residual=np.zeros((len(hs),upper+1))
    for d in range(1,math.isqrt(upper)+1):
        if not mu[d]: continue
        lo=(X//4//d+1)*d
        view=base[lo::d]
        ii=np.flatnonzero(view[:,0])
        y=lo+d*ii
        if not len(y): continue
        weights=np.array([W(y,d,L,h)*mu[d] for h in hs])
        c=view[ii]
        A+=weights@c
        terms=weights@(mu[y,None]*c)
        B[:,d.bit_length()-1]+=terms
        ab+=abs(terms)
        residual[:,y]+=weights
    loss=np.abs((residual[0,m]-residual[:,m])*(1-mu[m])) @ base[m]
    error=A-B.sum(axis=1)-real
    assert np.max(abs(error[0]))<1e-10 and np.max(abs(error)-loss)<1e-10
    Z=abs(A-1)+abs(B).sum(axis=1)
    return np.stack([Z,A,B.sum(axis=1),abs(B).sum(axis=1),ab,loss,error,B[:,0,:],np.broadcast_to(real,Z.shape)],axis=-1)

if __name__=='__main__':
    es=[18,20,22,24]
    offsets=(0,2,6,14)
    sieve_data=sieve(2**24+max(offsets))
    print('row = Z,A,B,dyad_l1,individual_l1,abs_loss,error,B1,R (normalized)')
    data=[]
    np.set_printoptions(precision=6,suppress=True,linewidth=150)
    for e in es:
        v=np.array([test(e,r,*sieve_data) for r in offsets])
        data.append(v)
        print(e,'h=.03: Z(p,single,double,parity),loss(p),dyad_l1(p),individual_l1(p)')
        print(np.c_[v[:,2,:,0],v[:,2,0,5],v[:,2,0,3:5]])
    data=np.concatenate(data)
    for j,h in enumerate([0,.01,.03,.06]):
        print('h',h,'medians')
        print(np.median(data[:,j],axis=0))
        print('min Z',data[:,j,:,0].min(0),'max Z',data[:,j,:,0].max(0),'max loss',data[:,j,:,5].max(0))


def spectral(e,sieve_data,h=.03):
    """n=X powers of two, all m odd. Compute centered Kloosterman blocks in physical coordinates."""
    prime,mu,largest=sieve_data
    X=2**e
    L=math.log(X)
    a=X//4
    b=X//2
    pmax=X-a-1
    idx=np.arange(a+1,b,2)
    D=np.zeros((e//2+1,len(idx)))
    for d in range(1,math.isqrt(b)+1,2):
        if not mu[d]: continue
        j=(-(a+1)*pow(2,-1,d))%d
        y=idx[j::d]
        D[d.bit_length()-1,j::d]+=mu[d]*mu[y]*W(y,d,L,h)/(a*singular(X))
    phi=np.arange(pmax+1)
    for p in np.flatnonzero(prime[:pmax+1]):
        phi[p::p]-=phi[p::p]//p
    split=math.floor(X**(.5-h/2))
    raw=np.zeros((e+1,len(idx)))
    cen=np.zeros_like(raw)
    cuts=sorted(set([2**j for j in range(1,e)]+[split+1,pmax+1]))
    cut=cuts.index(split+1)
    for j,(lo,stop) in enumerate(zip(cuts,cuts[1:])):
        hi=stop-1
        c=np.arange(lo|1,hi+1,2)
        amp=-mu[c]*np.log(c)
        cp=amp/phi[c]
        for v in range(1,min(pmax//lo,math.isqrt(X))+1,2):
            p=c*v
            ok=(p>=b+1)&(p<=pmax)
            raw[j,(pmax-p[ok])//2]+=amp[ok]
        if hi<math.isqrt(X):
            for r,w in zip(c,amp):
                i=pmax*pow(2,-1,int(r))%r
                skip=max(0,((pmax-2*i)//r-math.isqrt(X)+1)//2)
                if skip: raw[j,i:i+skip*r:r]+=w
        # center: sum_{c in band, (c,m)=1} amp(c)/phi(c) by inclusion-exclusion
        vec=np.zeros(hi+1)
        vec[c]=cp
        for t in range(1,min(hi,math.isqrt(X))+1,2):
            if not mu[t]: continue
            i=(-(a+1)*pow(2,-1,t))%t
            cen[j,i::t]+=mu[t]*vec[t::2*t].sum()
        for v in range(max(1, (a//hi)|1),math.isqrt(X)+1,2):
            t=np.arange((a//v+1)|1,b//v+1,2)
            t=t[t>math.isqrt(X)]
            if len(t)==0 or t.min()>hi: continue
            sub=t[t<=hi]
            val=np.zeros(len(sub))
            for k in range(1,hi//int(sub.min())+1,2):
                ok=sub*k<=hi
                val[ok]+=vec[sub[ok]*k]
            cen[j,(v*sub-a-1)//2]+=mu[sub]*val
        for i in [0,len(idx)//2,-1]:
            assert abs(cen[j,i]-cp[np.gcd(c,idx[i])==1].sum())<1e-9
    source=X-idx
    pp=largest[source]
    left=source.copy()
    while True:
        ok=left%pp==0
        if not ok.any(): break
        left[ok]//=pp[ok]
    assert np.allclose(raw.sum(0),np.where(left==1,np.log(pp.astype(float)),0))
    R=D@raw.T
    C=D@cen.T
    T=(R-C)[:,cut:]
    diag=np.sum(T*T)
    cross=np.sum(T.sum(1)**2)-diag
    adj=2*np.sum(T[:,1:]*T[:,:-1])
    return [abs(R.sum(1)).sum(),abs(T).sum(),abs(T.sum(1)).sum(),
            abs((R-C)[:,:cut].sum(1)).sum(),diag,cross,adj]

if __name__=='__main__':
    print('e, raw grouped c, high split c, high grouped c, low grouped c, diag, cross, adjacent')
    for e in (16,18,20,22):
        print(e,np.array(spectral(e,sieve_data)))
