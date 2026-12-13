"""OMQ1. Run D:/anaconda/python.exe -B probe.py in this directory."""
import os
for key in ('OMP','MKL','OPENBLAS','NUMEXPR'):
    os.environ[key+'_NUM_THREADS']='1'
import csv, math
import numpy as np
import mpmath as mp
from math import comb, isqrt, log, exp
mp.mp.dps=55
cases=(10**6,1048576,1021020,10**7,16777216,30030000,67108864,10**8)
top=max(cases)
def writer(name,header):
    f=open(name+'.csv','w',encoding='utf-8',newline='')
    w=csv.writer(f)
    w.writerow(header.split())
    return w.writerow
out=writer('scores','N M P J kappa rho model weighted_pairs signed_endpoint X excess X_centered X_rebased rho_w float_check endpoint_check')
node=writer('rough','N model cutoff Jscale pair_half O G B D B0 Yhalf signed_check B_log D_log B0_log Yhalf_log')
parts=writer('support','N model both_nonrough_X at_least_one_rough_X X_total Zsplit_check')

# Slot i represents 2i+1. Mark the small prime powers, then the unique large prime.
spf=np.zeros(top//2,np.int16)
om=np.zeros_like(spf,np.int8)
sf=np.ones_like(om,bool)
for p in range(3,isqrt(top)+1,2):
    if not spf[p//2]:
        a=spf[p//2::p]
        a[a==0]=p
        sf[p*p//2::p*p]=False
        d=p
        while d<=top:
            om[d//2::d]+=1
            d*=p
large=(2*np.flatnonzero(spf==0)[1:]+1).astype(np.int32)
for j in range(1,isqrt(top)+1,2):
    om[(large[:large.searchsorted(top//j+1)]*j)//2]+=1
pr=(2*np.flatnonzero(om==1)+1).astype(np.int32)
assert np.all(pr[pr.searchsorted(isqrt(top)+1):]==large)

def mul(a,b):
    v=[mp.mpf(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            v[i+j]+=x*y
    return v

def padsub(a,b):
    return [(a[i] if i<len(a) else 0)-(b[i] if i<len(b) else 0)
            for i in range(max(len(a),len(b)))]

def vec(pol,rho,kappa,J):
    # Coefficients after substituting z=(1-u)/8, with alternating signs absorbed.
    half=[mp.fsum(pol[i]*comb(i,j)/2**i for i in range(j,len(pol))) for j in range(len(pol))]
    e=[1/rho]
    for i in range(1,J+1):
        e.append(e[-1]*mp.log(rho)/i)
    d=mul(half,e)
    v=[mp.mpf(0)]*(J+1)
    for j in range(1,J+1,2):
        term=-2*d[j]/kappa/(4**j)
        for i in range(j+1):
            v[i]+=term*(comb(j,i)*3**(j-i))
    return v

def direct(pol,rho,kappa,J):
    # Independent float computation of the FULL difference at z and 1-z.
    def expand(x,y):
        a=np.zeros(J+1)
        for w in reversed(pol):
            a=x*a+np.r_[0.,y*a[:-1]]
            a[0]+=float(w)
        e=np.r_[1.,np.cumprod((2*y*log(rho))/np.arange(1,J+1))]
        return np.convolve(a,e)[:J+1]*float(rho)**(2*(x-1))
    return (expand(.125,-.125)-expand(.875,.125))/float(kappa)

def l1(a):
    return mp.fsum(map(abs,a))

def evaluate(n,marg,hist,low,one):
    M=int(marg.sum())
    P=int(marg[0])
    A=[mp.mpf(int(i))/M for i in marg]
    rho=A[0]
    J=math.ceil(log(35000*(1+log(n))**6)/log(4/3))
    K=[mp.mpf(1)]
    for p in pr[pr<=97].tolist():
        if n%p:
            u=mp.mpf(1)/(p-1)**2
            K=mul(K,[1-u,2*u,-u])
    k=K[0]
    base=mul(mul(A,A),K)
    ker=vec([mp.mpf(1)],rho,k,J)
    for name,count in hist.items():
        Z=[mp.mpf(int(i))/M for i in count]
        assert int(count.sum())==M
        pol=padsub(Z,base)
        v=vec(pol,rho,k,J)
        check=max(abs(direct(pol,rho,k,J)-np.array(v,float)))
        ep=Z[0]/(k*rho**2)-1
        err=abs(ep-mp.fsum(v))
        assert check<1e-10 and err<mp.mpf('1e-35'),(name,check,err)
        X=l1(v)
        centered=l1([a-ep*b/mp.fsum(ker) for a,b in zip(v,ker)])
        Aw=[mp.mpf(int(i))/M for i in one[name]]
        rebased=float(l1(vec(padsub(Z,mul(mul(Aw,Aw),K)),Aw[0],k,J))) if Aw[0] else ''
        out([n,M,P,J,float(k),float(rho),name,count[0],float(ep),float(X),
             mp.nstr(X-abs(ep),12),float(centered),rebased,float(Aw[0]),check,float(err)])
        if name in low:
            rest=vec([mp.mpf(int(i))/M for i in count-low[name]],rho,k,J)
            core=vec(padsub([mp.mpf(int(i))/M for i in low[name]],base),rho,k,J)
            parts([n,name,float(l1(core)),float(l1(rest)),float(X),
                   float(l1([x-y-z for x,y,z in zip(v,rest,core)]))])
        print(n,name,float(X),float(centered),rebased,flush=True)

def rough_sums(n,z,p,colors,T):
    # Half interval in I. Cutoff h=1/16 only for the numerical diagnostic.
    p=p[(2*p<n)&(n%p!=0)]
    r=n-p
    i=r//2
    mu=sf[i].astype(np.int8)*(1-2*(om[i]%2))
    good=(mu!=0)&((spf[i]==0)|(spf[i]>z))
    p0,r0=p[good],r[good]
    mu0=mu[good]
    lr=np.log(r0)
    H=np.full(len(r0),.5)
    G=np.zeros(len(r0))
    # Only squarefree odd divisors < sqrt(r) can contribute to H.
    pos=np.full(n//2,-1,np.int32)
    pos[r0//2]=np.arange(len(r0),dtype=np.int32)
    blocks=[]
    for d in range(z+1+(z%2),isqrt(n)+1,2):
        if not sf[d//2] or (spf[d//2] and spf[d//2]<=z):continue
        a=pos[(d*d)//2::d]
        a=a[a>=0]
        if not len(a):continue
        t=.5-log(d)/lr[a]
        s=t*16-1
        f=np.where(s>=1,t,0.)
        ix=(s>0)&(s<1)
        u=s[ix]
        f[ix]=t[ix]/(1+np.exp(np.clip(1/u-1/(1-u),-700,700)))
        md=1-2*int(om[d//2]%2)
        b=r0[a]//d
        mb=1-2*(om[b//2]%2)
        assert np.all(md*mu0[a]==mb)
        H[a]+=md*f
        G[a]+=(md-mb)*(t-f)
        blocks.append((d.bit_length()-1,a,md*f))
    assert np.max(abs((1-mu0)*H+G-(om[r0//2]==1)))<1e-11
    for name,func in colors.items():
        wp,wr=func(p//2,r//2)
        w=wp[good].astype(float)
        c=wr[good]
        nu=1-c*(1-mu0)
        twist=w*nu
        ly=np.log(p0)
        B=np.zeros((n.bit_length(),2))
        B[0]=[twist.sum()/2,twist@ly/2]
        for j,a,v in blocks:
            h=twist[a]*v
            B[j]+=[h.sum(),h@ly[a]]
        pair=w@(c*(om[r0//2]==1))
        ordinary=w@H
        middle=(w*c)@G
        raw=wp.astype(float)*(sf[i]-wr*(sf[i]-mu))
        err=abs(ordinary+middle-B[:,0].sum()-pair)
        assert err<1e-7
        node([n,name,z,T,pair,ordinary,middle,B[:,0].sum(),abs(B[:,0]).sum(),
              B[0,0],raw.sum()/2,err,B[:,1].sum(),abs(B[:,1]).sum(),B[0,1],raw@np.log(p)/2])

def run(n):
    z=int(exp(.35*log(n)**.8))
    p=pr[:pr.searchsorted(n)]
    valid=np.ones(n//2,bool)
    valid[0]=valid[-1]=False
    for q in p[(p<=isqrt(n))&(n%p==0)]:
        valid[q//2::q]=False
    d=n
    for q in [2]+p[:p.searchsorted(isqrt(n)+1)].tolist():
        while d%q==0:d//=q
    if d>1:valid[d//2::d]=False
    assert valid.sum()==math.prod([1])*(valid[::-1].sum()) and np.array_equal(valid,valid[::-1])
    rng=np.random.default_rng(n)
    coin=2*rng.integers(0,2,len(p),dtype=np.int8)-1
    independent=np.zeros(n//2,np.int8)
    independent[p//2]=coin
    left=p[(2*p<n)&(om[(n-p)//2]==1)]
    # U: opposite colours on each prime pair; retain the independent toss elsewhere.
    col=independent.copy()
    col[(n-left)//2]=-col[left//2]
    if n//2%2 and om[n//4]==1:col[n//4]=-1
    chi=np.ones(n//2,np.int8)
    neg=p[col[p//2]<0]
    j=neg.searchsorted(isqrt(n)+1)
    for q in neg[:j].tolist():
        a=q
        while a<n:
            chi[a//2::a]*=-1
            a*=q
    for a in range(1,isqrt(n)+1,2):
        chi[(neg[j:neg.searchsorted((n-1)//a+1)]*a)//2]*=-1
    assert np.all(chi[p//2]==col[p//2])
    def ones(i):return np.ones_like(i,dtype=np.int8)
    def lam(i):return 1-2*(om[i]%2)
    def two(f):return lambda i,j:(f(i),f(j))
    def reflect(i,j):
        a=1-lam(i)*lam(j)
        return a,a
    def shadow(i,j):
        a=1-((om[i]==1)&(om[j]==1)).astype(np.int8)
        return a,a
    colors=dict(true=two(ones),Selberg=two(lambda i:1+lam(i)),reflect=reflect,
                U=two(lambda i:1+col[i]),nu=two(lambda i:1+chi[i]*sf[i]*(om[i]%2)),
                color=two(lambda i:1+chi[i]),V=shadow,random=two(lambda i:1+independent[i]),
                literal_U=two(lambda i:2*(col[i]==1).astype(np.int8)))
    hist={name:np.zeros(40,np.int64) for name in colors}
    one={name:np.zeros(20,np.int64) for name in colors}
    low={name:np.zeros(40,np.int64) for name in ['true','Selberg','reflect','V']}
    marg=np.zeros(20,np.int64)
    def add(h,s,a,b):
        h[:-2]+=np.bincount(s,weights=a*b,minlength=len(h)-2).astype(np.int64)
        h[1:-1]+=np.bincount(s,weights=a+b-2*a*b,minlength=len(h)-2).astype(np.int64)
        h[2:]+=np.bincount(s,weights=(1-a)*(1-b),minlength=len(h)-2).astype(np.int64)
    for start in range(0,n//2,700000):
        i=(start+np.flatnonzero(valid[start:start+700000])).astype(np.int32)
        j=n//2-1-i
        x=om[i]-1
        s=x+om[j]-1
        marg+=np.bincount(x,minlength=20)
        lr=(spf[i]>0)&(spf[i]<=z)&(spf[j]>0)&(spf[j]<=z)
        for name,func in colors.items():
            a,b=func(i,j)
            add(hist[name],s,a,b)
            one[name][:-1]+=np.bincount(x,weights=a,minlength=19).astype(np.int64)
            one[name][1:]+=np.bincount(x,weights=1-a,minlength=19).astype(np.int64)
            if name in low:add(low[name],s[lr],a[lr],b[lr])
    assert hist['true'][0]==2*len(left)
    for name in set(colors)-{'random','true'}:assert hist[name][0]==0
    evaluate(n,marg,hist,low,one)
    kap=math.prod(1-1/(q-1)**2 for q in pr[pr<=97].tolist() if n%q)
    rough_sums(n,z,p,colors,kap*int(marg[0])**2/(2*int(marg.sum())))

for n in cases:run(n)
