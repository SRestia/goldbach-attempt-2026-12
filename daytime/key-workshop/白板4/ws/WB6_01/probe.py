"""WB6_01. Run with python -B, OMP_NUM_THREADS=1. Natural logs."""
import os
os.environ["OMP_NUM_THREADS"]="1"
import math, sys
import numpy as np

def arithmetic(n):
    mu=np.ones(n+1,np.int8)
    mu[0]=0
    isp=np.ones(n+1,bool)
    isp[:2]=False
    for p in range(2,math.isqrt(n)+1):
        if isp[p]: isp[p*p::p]=False
    lam=np.zeros(n+1)
    for p in np.flatnonzero(isp):
        p=int(p)
        mu[p::p]*=-1
        if p*p<=n: mu[p*p::p*p]=0
        k=p
        while k<=n:
            lam[k]=math.log(p)
            k*=p
    return mu,isp,lam

def divisors(x,mu):
    # All arguments are coprime to 30
    ids=np.zeros(int(x.max())+1,np.int32)
    ids[x]=np.arange(1,x.size+1,dtype=np.int32)
    rows=[]; ds=[]
    for d in range(1,math.isqrt(int(x.max()))+1):
        if math.gcd(d,30)>1: continue
        ii=ids[d*d::d]
        q=np.flatnonzero(ii).astype(np.int32)+d
        jj=ii[q-d]-1
        if mu[d]:
            rows.append(jj); ds.append(np.full(q.size,d,np.int32))
        keep=(q>d)&(mu[q]!=0)
        rows.append(jj[keep]); ds.append(q[keep])
    i=np.concatenate(rows); d=np.concatenate(ds)
    cnt=np.bincount(i,minlength=len(x))
    begin=np.cumsum(cnt)-cnt
    return d[np.argsort(i,kind="stable")],cnt,begin

def check(n):
    L=math.log(n); J=math.ceil(L); w=L/J
    M=n/2
    mu,isp,lam=arithmetic(n)
    m=np.arange((n+3)//4,(3*n)//4+1,dtype=np.int32)
    m=m[(np.gcd(m,30)==1)&(np.gcd(n-m,30)==1)]
    assert (m[::-1]==n-m).all()
    rho=sum(math.gcd(a*(n-a),30)==1 for a in range(30))/30
    d,cnt,start=divisors(m,mu)
    lg=np.log(np.arange(1,n+1,dtype=float)); lg=np.r_[0.,lg]
    c=-np.add.reduceat(mu[d]*lg[d]*(lg[m.repeat(cnt)]-lg[d]),start)
    v=lam[m]
    dual=c+(L-lg[m])*v
    T=L*L*v*v[::-1]-dual*dual[::-1]
    pp=isp[m]&isp[n-m]
    rng=np.random.default_rng(601+n)
    mask=rng.integers(0,2,len(m))
    mask[pp & (2*m>n)]=1-mask[::-1][pp & (2*m>n)]
    mask[2*m==n]=0
    u=np.where(isp[m],2*mask,1)
    W=np.stack([np.ones(len(m)),u*u[::-1],(~pp).astype(int)])
    # Order of components: true, oriented random half, V0, CRT model
    hist=np.zeros((4,2*J+1,5))
    def insert(x,y,weights,model=False):
        r=x+y
        idx=np.minimum(np.floor(r/w).astype(int),2*J)
        h=idx*w-r
        a=L*r-2*x*y
        b=(2/3)*(L-r)
        for j,f in enumerate([h*h*(a+h*(b-h/6)),h*(2*a+h*(3*b-2*h/3)),
                              a+h*(3*b-h),b-2*h/3,np.full(len(r),-1/6)]):
            for k,weight in enumerate(weights):
                hist[3 if model else k,:,j]+=np.bincount(idx,weight*f,minlength=2*J+1)
    prods=cnt*cnt[::-1]
    ends=prods.cumsum()
    i=0
    while i<len(m):
        j=min(len(m),1+ends.searchsorted(ends[i]+400000))
        t=np.arange(prods[i:j].sum())
        row=np.repeat(np.arange(i,j),prods[i:j])
        t-=ends[row]-prods[row]-(ends[i]-prods[i])
        a=d[start[row]+t//cnt[::-1][row]]
        b=d[start[::-1][row]+t%cnt[::-1][row]]
        insert(lg[a],lg[b],W[:,row]*(mu[a]*mu[b]))
        i=j
    # CRT density, symmetric in d,e
    pool=np.flatnonzero((mu!=0)&(np.gcd(np.arange(n+1),30)==1))
    for a in pool[pool<=math.isqrt(n)]:
        b=pool[pool.searchsorted(a):pool.searchsorted(n//a,side="right")]
        g=np.gcd(a,b)
        wt=M*rho*float(mu[a])*mu[b]*(1+(b>a).astype(int))*g*(n%g==0)/(a*b)
        insert(lg[a],lg[b],[wt],True)
    # Integrate triangles forward from 0 for h<=L, backwards from 2L otherwise.
    def shift(p,step):
        return np.array([sum(math.comb(j,k)*step**(j-k)*p[:,j] for j in range(k,5))
                        for k in range(5)]).T
    low=np.zeros((4,J+1)); high=low.copy()
    p=np.zeros((4,5))
    for j in range(J):
        p=shift(p+hist[:,j],w)
        low[:,j+1]=p[:,0]
    p=np.zeros((4,5))
    for j in range(2*J,J,-1):
        p=shift(p,-w)+hist[:,j-1]
        high[:,j-1-J]=p[:,0]
    bands=np.c_[np.diff(low),-np.diff(high)]
    total=W@T
    err=max(abs(bands.sum(axis=1)[:3]-total))/(M*L)
    assert err<1e-6,err
    delta=(bands[:3]-bands[3])/(M*w)
    print(n,J,len(m),pp.sum(), "model,T,U,V / ML", np.round(np.r_[low[3,-1],total]/(M*L),5),
          "mins",delta.min(axis=1).round(5),"j",delta.argmin(axis=1),
          "max",delta[0].max().round(5),"error",format(err,".2g"),flush=True)
    if os.environ.get('DETAIL'):
        print('j,model,true-model,U-model,V-model in Mw')
        for j in range(2*J):
            print(j,*np.round(np.r_[bands[3,j]/(M*w),delta[:,j]],5))
if __name__=="__main__":
    for n in map(int,sys.argv[1:]): check(n)


