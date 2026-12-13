"""Run from RWB6_B with D:/anaconda/python.exe -B audit.py. No external I/O."""
import os
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from math import log,ceil,isqrt,gcd
from fractions import Fraction as F
import csv
import baseline

def floorroot(n,b):
    x=int(n**(1/b))
    assert x**b<=n<(x+2)**b or (x-1)**b<=n<x**b
    return x+int((x+1)**b<=n)-int(x**b>n)
def tag(x,n):
    return 2*int(x**9>n)+2*int(x**9>n*n)+int(x%4==3)
def short(n,T):
    # Independent direct residue count in the last incomplete block of units
    ans=[F(0)]*6
    mu=[1]*(T+1)
    for d in range(2,T+1):
        mu[d]=-sum(mu[j] for j in range(1,d) if d%j==0)
    for k in range(3,T+1,2):
        if not mu[k] or gcd(n,k)!=1:continue
        j=tag(max(p for p in range(2,k+1) if k%p==0 and all(p%q for q in range(2,p))),n)
        u=[a for a in range(1,k) if gcd(a,k)==1]
        for d in range(1,T//k+1):
            if mu[d] and gcd(d,k)==1:
                rem=((n-2)//d-int(d==1))%k
                block=range(1+int(d==1),1+int(d==1)+rem)
                D=sum((d*t-n)%k==0 for t in block)-F(sum(gcd(t,k)==1 for t in block),len(u))
                ans[j]+=mu[k]*mu[d]*D
    return ans

ns=[b+2*i for b in [10**6,2**21,2**22,10**7,2**24] for i in range(10)]
M=max(ns)
spf=np.arange(M+1,dtype=np.int32)
for p in range(isqrt(M),1,-1):
    spf[p*p::p]=p
mu=np.ones(M+1,dtype=np.int8)
# All factors <=sqrt(M), then toggle the remaining large prime once.
res=np.arange(M+1,dtype=np.int32)
for p in range(2,isqrt(M)+1):
    if spf[p]!=p:continue
    mu[p::p]*=-1
    mu[p*p::p*p]=0
    res[p::p]//=p
mu[res>1]*=-1
del res
rows=[]
def run(n):
    orig,info=baseline.run(n,spf)
    z=floorroot(n,3)
    T=n//(8*ceil(log(n))**4)
    assert T<z and T==info[2]
    low=short(n,T)
    v=[F(0)]*6
    V=F(1)
    for p in range(3,z+1,2):
        if spf[p]==p and n%p:
            v[tag(p,n)]+=V/(p-1)
            V*=F(p-2,p-1)
    assert 1-sum(v)==V
    def save(name,A,C,score,pp=None,bb=None,count=0):
        assert A>0 and 6*(A*V-C-sum(low))==sum(score)*A*V
        if pp is not None: assert pp-bb==C
        w=[score[i]*A*V/6+low[i]+A*v[i] for i in range(6)]
        assert sum(w)==A-C
        rows.append([n,name,A,C,pp,bb,count,max(score)<=F(4,5),float(max(score)),V,*v,*low,*w,*score])
        return w
    for name,(top,C,A,score,_) in orig.items():
        save(name,A,C,score,info[0] if name=='P' else None,info[1] if name=='P' else None)
    # Independent rough list by crossing out multiples
    ok=np.ones(n-1,bool)
    ok[:2]=False
    for p in range(2,z+1):
        if spf[p]==p:ok[p::p]=False
    m=np.where(ok)[0].astype(np.int32)
    r=n-m
    f,s=spf[m],spf[r]
    P=m==f
    R=ok[r]
    RP=(s==r)&R
    PP=P&RP
    BB=(~P)&R&(~RP)
    a=2*P.astype(np.int8)-1
    g=np.full(len(m),-1,dtype=np.int8)
    g[~R]=np.array([tag(i,n) for i in range(z+1)],np.int8)[s[~R]]
    def bins(weights,tags=g):
        return [int(weights[tags==i].sum(dtype=np.int64)) for i in range(6)]
    A=int(a.sum())
    W=bins(a)
    pp,bb=int(PP.sum()),int(BB.sum())
    assert (pp,bb)==info[:2]
    def record(name,A,W,C,pp=None,bb=None,count=0):
        scores=[6*(F(W[i])-A*v[i]-low[i])/(A*V) for i in range(6)]
        if name=="truth":
            assert (C,A,scores)==orig["P"][1:4]
        else:save(name,A,C,scores,pp,bb,count)
        return scores
    base=record("truth",A,W,pp-bb)
    # Matching shadow: all four endpoints have no small prime factor in a d,e co-test.
    # Fix the two ordered pair counts and exchange only nonrough partners.
    dmin=floorroot(n**27,100)
    D=(s>dmin)&(g>=4)&(mu[r]==1)&(np.gcd(m,r)==1)
    assert (z+1)**5*(dmin+1)**5>n**3
    def switch(j):
        Bidx=np.where(D&(~P)&(g==j)&(mu[m]==1))[0]
        Pidx=np.where(D&P&(g==9-j))[0]
        size=min(len(Bidx),len(Pidx))
        i,k=Bidx[:size],Pidx[:size]
        use=(np.gcd(m[i],r[k])==1)&(np.gcd(m[k],r[i])==1)
        return i[use],k[use]
    j=max([4,5],key=lambda j:base[j]+12*len(switch(j)[0])/(A*V))
    i,k=switch(j)
    u=len(i)
    assert len(set(np.concatenate([m[i],m[k],r[i],r[k]]).tolist()))==4*u
    gs=g.copy()
    gs[i],gs[k]=g[k],g[i]
    w=bins(a,gs)
    assert w[j]-W[j]==2*u and w[9-j]-W[9-j]==-2*u
    record('permute',A,w,pp-bb,pp,bb,u)
    # A composite-only change at m>T keeps every short coefficient; no companion change
    # contributes because the opposite endpoint is nonrough.
    elig=(~P)&(mu[m]==1)&(m>T)&(s>floorroot(n*n,9))&(mu[r]==1)&(np.gcd(m,r)==1)
    j=max((4,5),key=lambda h:base[h])
    u1,u2=(np.flatnonzero(elig&(g==h)) for h in (j,9-j))
    u=min(len(u1),len(u2))
    aa=a.copy()
    aa[u1[:u]]=0
    aa[u2[:u]]=-2
    assert int(aa.sum())==A and np.all(aa[R]==a[R])
    w=bins(aa)
    assert w[j]==W[j]+u and w[9-j]==W[9-j]-u
    record('Bonly',A,w,pp-bb,pp,bb,u)
    # B-D x B-D -> B-B and D-D. Choose both D > N^.30.
    idx=np.where(D&(~P)&(mu[m]==1)&(s>floorroot(n**3,10)))[0]
    i,k=idx[0:len(idx)//2*2:2],idx[1::2]
    use=(np.gcd(m[i],m[k])==1)&(np.gcd(r[i],r[k])==1)
    idx=np.concatenate((i[use],k[use]))
    gs=g.copy()
    gs[idx]=-1
    record('permuteBB',A,bins(a,gs),pp-bb-len(idx),pp,bb+len(idx),len(idx)//2)
    # Exact blocks of K independent of A. Right correction charged by smallest prime mod 4.
    Htag=4+(s%4==3).astype(np.int8)
    for label,K,cut in [('sync',6,z),('balanced',24,floorroot(n**2,5))]:
        ix=np.where(BB&(m<r)&(f>cut)&(s>cut)&(mu[m]==1)&(mu[r]==1)&(np.gcd(m,r)==1))[0]
        t=len(ix)//K
        ix=ix[:t*K]
        left=np.ones_like(a)
        left[ix]=0
        left[ix[::K]]=K
        left[np.searchsorted(m,r[ix])]=left[ix]
        assert int((a*left).sum())==A and bins(a*left)==W
        gain=2*t*K*(K-1)
        assert int((left[BB].astype('i')**2).sum())==bb+gain
        record(label+'_bare',A,W,pp-bb,pp,bb,t)
        diff=bins(a.astype('i')*left*(1-left),Htag)
        assert sum(diff)==gain
        record(label+'_full',A,[x+y for x,y in zip(W,diff)],pp-bb-gain,pp,bb+gain,t)
    # D5_1, on squarefree rough m only. Keep squares unchanged.
    aa=np.where(mu[m]!=0,-3*mu[m]+mu[r],2*a)
    assert np.all(aa[PP]==2)
    record('D5',F(int(aa.sum()),2),[F(x,2) for x in bins(aa)],F(int(aa[R].sum()),2))
    # Matched leaf weights at p + kq = N. Center signs balanced independently of AP.
    leaf=P&(m>n//2)&(~R)&(s<=z)
    q=r//s
    leaf&=(q>z)&(spf[q]==q)&(spf[n-q]!=n-q)
    choices=sorted(range(6),key=lambda h:-int((leaf&(g==h)).sum()))
    one,two=(np.where(leaf&(g==h))[0] for h in choices[:2])
    t=min(len(one),len(two))
    # Use disjoint centers and one leaf per center. Keep every PP point fixed.
    used=set()
    def distinct(indices):
        picks=[]
        for i in indices:
            h=int(q[i])
            if h not in used:
                picks.append(i)
                used.add(h)
                if len(picks)==t: break
        return picks
    b,c=distinct(one),distinct(two)
    t=min(len(b),len(c))
    b,c=b[:t],c[:t]
    plus,minus=np.searchsorted(m,q[b]),np.searchsorted(m,q[c])
    star=a.copy()
    star[b]=star[plus]=2
    star[c]=star[minus]=0
    assert int(star.sum())==A and np.all(star[PP]==1)
    record("star",A,bins(star),int(star[R].sum()),count=t)
    # Bounded degree stars with independent signs, k=3*ell (DY0 type).
    # Only P entries receive weights 1+epsilon_q/2; the right H is fixed.
    dy=2*a
    rng=np.random.default_rng(n+711)
    centers={}
    for k in [15,21,33,39,51]:
        ii=np.flatnonzero(P&(5*m>2*n)&(20*m<9*n)&(r%k==0))
        qq=r[ii]//k
        good=(qq>z)&(spf[qq]==qq)&(spf[n-qq]!=n-qq)
        for i,h in zip(ii[good],qq[good]):
            if h not in centers:centers[h]=int(rng.choice([-1,1]))
            assert dy[i]==2
            dy[i]+=centers[h]
    for h,eps in centers.items():
        dy[np.searchsorted(m,h)]+=eps
    assert np.all(dy[PP]==2)
    record('DYstar',F(int(dy.sum()),2),[F(x,2) for x in bins(dy)],F(int(dy[R].sum()),2),count=len(centers))
    # MC-shaped sign experiment, not a low-discrepancy certificate
    ps=m[P]
    small=np.array([p for p in range(2,z+1) if spf[p]==p],dtype=np.int32)
    sign=np.ones(n,dtype=np.int8)
    rng=np.random.default_rng(n+123)
    for primes in (ps,small):
        sign[primes]=2*rng.integers(0,2,len(primes),dtype=np.int8)-1
    for typ in ['half','signU']:
        if typ=='signU':
            both=np.concatenate([m[PP&(m<r)],small[spf[n-small]==n-small]])
            sign[n-both]=-sign[both]
            if spf[n//2]==n//2:sign[n//2]=-1
        h=1+sign[f]*sign[m//f]
        hh=h[np.searchsorted(m,r[R])]
        wt=a*h
        tot=int(wt.sum())
        w=bins(wt)
        record(typ+'_bare',tot,w,int(wt[R].sum()))
        corr=bins(wt[R]*(1-hh),Htag[R])
        pp2=int((h[PP]*h[np.searchsorted(m,r[PP])]).sum())
        bb2=int((h[BB]*h[np.searchsorted(m,r[BB])]).sum())
        if typ=='signU':assert pp2==0
        record(typ+'_full',tot,[x+y for x,y in zip(w,corr)],int((wt[R]*hh).sum()),pp2,bb2)
    # Selberg left multiplier has A<=0. Test raw inequalities without division.
    ax=-2*int((~P).sum())
    wx=bins(a*(~P)*2)
    assert ax<0 and any(wx[i]-ax*v[i]-low[i]>F(2,15)*ax*V for i in range(6))

if __name__=='__main__':
    for n in ns:run(n)
    with open('scores.csv','w',encoding='utf-8',newline='') as out:
        wr=csv.writer(out)
        wr.writerow(['N','name','A','C','PP','BB','blocks','pass','max_decimal','V']+
                    [name+str(i) for name in ['v','low','W','s'] for i in range(6)])
        wr.writerows(rows)
    for name in dict.fromkeys(row[1] for row in rows):
        rr=[row for row in rows if row[1]==name]
        hi=[max(row[-6:]) for row in rr]
        print(name,sum(row[7] for row in rr),round(float(min(hi)),6),round(float(max(hi)),6),
              'minC',float(min(row[3] for row in rr)),'ex',rr[-10][2:7],round(float(hi[-10]),6))
