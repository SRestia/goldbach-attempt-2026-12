import os
for t in ('OMP','OPENBLAS','MKL','NUMEXPR'):
    os.environ[t+'_NUM_THREADS']='1'
import numpy as np, csv, math, itertools
from math import log, ceil, comb, sqrt
from scipy.special import loggamma
from numpy.polynomial.polynomial import polyval
def output(name,keys):
    f=open(name+'.csv','w',newline='',encoding='utf-8')
    w=csv.writer(f)
    w.writerow(keys.split())
    return w.writerow
summary=output('scores','N family model M a b K score first local residual local_frac firstL firstD E_noEuler E_conn E_peak_order E_peak')
steps=output('orders','N family k value cost cumulative local_or_small residual_or_large marginal_CC raw_CC raw_small raw_large')
aux=output('checks','N family check error')
new=output('budget','N model J K0 X Xratio L2ratio signed first_X odd1 odd3 odd5 odd7 X_eighth first_eighth first_coeff coeff_norm_2plus')
from functools import lru_cache
@lru_cache(None)
def recenter(K):
    return np.array([[comb(j,i)*(-.75)**(j-i)*.25**i if j>=i else 0. for j in range(1,K+1,2)] for i in range(K+1)])
diag=output('diagnosis','N family E E_marg E_connected E_cross k_peak coeff marg_part joint_part Euler_delta_peak')
ns=sorted(set([510510*j for j in range(1,21)]+[210,2310,30030,1412,1718,2642,2672,2936,10006,65536,262144,10**6,10**7,2**20-2,2**20,2**20+2]+[2**k for k in range(14,20)]))
limit=max(ns)
# odd integers only, arrays indexed by the integer itself
P=np.zeros(limit+1,'i')
for p in range(3,limit+1,2):
    if P[p]==0: P[p::2*p]=p
pr=np.flatnonzero(P==np.arange(limit+1))[1:]
om=np.zeros(limit+1,'b')
sf=np.ones(limit+1,bool)
for p in pr.tolist():
    sf[p*p::2*p*p]=False
    d=p
    while d<=limit:
        om[d::2*d]+=1
        d*=p
def base(n):
    u=np.ones(n//2,bool)
    u[0]=u[-1]=False
    d=n
    while not d%2:d//=2
    while d>1:
        p=int(P[d]);u[p//2::p]=False
        while d%p==0:d//=p
    return u
def first(x,t,ks):
    v=np.flatnonzero(x>t)
    return ks[v[0]] if len(v) else 0
def shift(h,x,r):
    return np.array([r**j*sum(comb(i,j)*h[i]*x**(i-j) for i in range(j,len(h))) for j in range(len(h))])
def expc(x,k):
    return np.r_[1.,np.cumprod(x/np.arange(1,k+1))]
def maskprime(p,n):return (pr<=p)&(n%pr!=0)
def w07(n,h,H,m,x,small=False):
    rho=h[0];K=ceil(log(35000*(1+log(n))**6)/log(4/3))
    E=expc(1.5*log(rho),K)/rho
    local=np.array([1.])
    for p in pr[pr<=97]:
        if n%p:local=np.convolve(local,[1-.25/(p-1)**2,.75/(p-1)**2,-.5625/(p-1)**2])
    local[0]-=1
    A=shift(h,.5,.75)
    ks=np.arange(1,K+1,2)
    L=np.convolve(E,np.convolve(local,np.convolve(A,A)))[ks]
    h2=np.convolve(h,h)
    for lab,v in H.items():
        d=np.polynomial.polynomial.polysub(v,h2)
        if lab in ('true','scan'):
            # Start from the composite block. The joint histogram is used only as a check.
            cc=(x>0)&(x[::-1]>0)
            joint=np.bincount((x+x[::-1])[cc],minlength=len(h2))/m
            joint[0]+=cc.mean()
            joint[:len(h)]-=2*np.bincount(x[cc],minlength=len(h))/m
            a1=h.copy();a1[0]-=1
            raw=joint-np.convolve(a1,a1)
            err=max(abs(np.polynomial.polynomial.polysub(raw,d)))
            assert err<2e-14
            if not small:aux([n,'W07','CC',err])
            d=raw
        g=np.convolve(E,shift(d,.5,.75))[ks]
        D=g-L
        kap=math.prod(1-1/(int(p)-1)**2 for p in pr[pr<=97] if n%p)
        vec=2*D*(2/3)**ks
        vals=np.cumsum(abs(vec))
        coef=recenter(K)@vec/kap
        assert abs(coef@((-1.)**np.arange(K+1))+sum(vec)/kap)<1e-11
        cum=np.cumsum(abs(coef))
        assert cum[-1]<=vals[-1]/kap+1e-12
        new([n,lab,K,kap,vals[-1],vals[-1]/kap,12/sqrt(65)*np.linalg.norm(D)/kap,sum(vec),first(vals,.5*kap,ks),*vec[:4],cum[-1],first(cum,.5,np.arange(K+1)) if cum[-1]>.5 else -1,coef[0],sum(abs(coef[2:]))])
        tl=np.sqrt(np.cumsum(L**2));td=np.sqrt(np.cumsum(D**2));score=tl+td
        summary([n,'W07',lab,m,rho,h@np.arange(len(h)),K,score[-1],first(score,.48,ks),tl[-1],td[-1],tl[-1]/score[-1],first(tl,.35,ks),first(td,.13,ks)])
        if lab=='true' and not small:
            for i,k in enumerate(ks):steps([n,'W07',k,g[i],abs(L[i])+abs(D[i]),score[i],L[i],D[i]])
            z=.5+.75*np.exp(2j*np.pi*np.arange(256)/256)
            F=lambda z:rho**(2*(z-1))*polyval(z,d)
            aux([n,'W07','odd',abs(np.linalg.norm(g)-np.mean(abs((F(z)-F(1-z))/2)**2)**.5)])
def energy(n,h,H,m,kind):
    w=kind=='W10'; r=1.5 if w else 1.25
    t=r*np.exp(2j*np.pi*np.arange(1024)/1024)
    if w:
        B0=np.ones_like(t)
        for k in range(2,65): B0*=(1+t/k)**2*np.exp(-2*t/k)
        B=B0.copy()
        for p in pr[(pr>=7)&(pr<=65)]:
            if n%p:
                u=t/(p-1)
                B*=(1+u)/(1-u)*np.exp(-2*u)
    else:
        p=pr[pr<=1000];p=p[n%p!=0].astype(float)
        b=2*(p-1)/(p*p-2)
        B=np.exp(2*((1-np.euler_gamma)*t-loggamma(2+t))+(np.log1p(t[:,None]*b)-t[:,None]*b).sum(axis=1))
    low=3 if w else 2; ks=np.arange(low,512)
    for lab,v in H.items():
        if not v.sum():continue
        v=v/v.sum()
        a=v@np.arange(len(v))
        f=polyval(1+t,v)*np.exp(-a*t)
        g=np.fft.fft(f/B)/1024
        assert max(abs(g[ks].imag))<1e-8
        v2=g[ks].real**2
        c=v2.cumsum();peak=ks[np.argmax(v2)]
        row=[n,kind,lab,m,h[0],a,511,c[-1],first(c,.18 if w else 225/256,ks),'','','','','']
        if lab=='true':
            alt=np.fft.fft(f/B0)/1024 if w else g
            gm=np.fft.fft(polyval(1+t,h)**2*np.exp(-a*t)/B)/1024
            gj=g-gm
            diag([n,kind,c[-1],sum(abs(gm[ks])**2),sum(abs(gj[ks])**2),2*np.vdot(gm[ks],gj[ks]).real,peak,g[peak].real,gm[peak].real,gj[peak].real,(g[peak]-alt[peak]).real if w else ''])
            conn=np.fft.fft((polyval(1+t,v)-polyval(1+t,h)**2)*np.exp(-a*(1+t))/h[0]**2)/1024
            row.extend([sum(abs(alt[ks])**2) if w else '',sum(abs(conn[2:512])**2)/(r*r*(r*r-1)),peak,max(v2)])
            for i,k in enumerate(ks):
                steps([n,kind,k,g[k].real,v2[i],c[i],(g[k]-alt[k]).real if w else '',alt[k].real if w else ''])
            gg=np.fft.fft((f/B)[::2])/512
            aux([n,kind,'fft',abs(sum(abs(gg[low:256])**2)-c[-1])])
        summary(row)
def cutoff(n):
    x=int(n**.9)
    while x**10>n**9:x-=1
    while (x+1)**10<=n**9:x+=1
    return x
def divisors(v,k):
    factors=[]
    for _ in range(k):
        factors.append(P[v]); v=v//factors[-1]
    assert np.all(v==1)
    out=[]
    for i in range(1,k+1):
        for S in itertools.combinations(factors,i):
            out.append((i,np.prod(S,axis=0,dtype=np.int64)))
    return out
def split(n,m,x,y,s):
    small=np.zeros(2*s-1,np.int64); big=small.copy()
    D=cutoff(n)
    for j in range(1,s):
        for k in range(1,s):
            v=m[(x==j)&(y==k)]
            if not len(v): continue
            v=v.astype(np.int64)
            A=divisors(v//P[v],j);B=divisors((n-v)//P[n-v],k)
            for i,d in A:
                for l,e in B:
                    cnt=(d*e<=D).sum()
                    small[i+l]+=cnt;big[i+l]+=len(d)-cnt
    return small,big
def k22(n,m,x,h,H,u):
    M=len(m);s=len(h);y=x[::-1];K=ceil(50*log(log(n)));r=1.25
    a=h[0];b=h@np.arange(s)
    mat=np.bincount(x.astype(int)*s+y,minlength=s*s).reshape(s,s)
    raw=np.zeros(2*s-1,np.int64);marg=np.zeros_like(raw)
    counts=np.bincount(x)
    for j in range(1,s):
        for k in range(1,s):
            for i in range(1,j+1):
                for l in range(1,k+1):
                    t=comb(j,i)*comb(k,l)
                    raw[i+l]+=mat[j,k]*t;marg[i+l]+=counts[j]*counts[k]*t
    small,big=split(n,m,x,y,s)
    assert np.array_equal(small+big,raw)
    def transform(v):return np.convolve(v*r**np.arange(len(v)),expc(-2*b*r,K))[:K+1]*np.exp(-2*b)/a**2
    G=transform((raw*M-marg)/M**2)
    pre=transform((small*M-marg)/M**2)
    add=transform(big/M)
    mar=transform(marg/M**2)
    cc=transform(raw/M)
    def pad(v):return np.pad(v,(0,K+1-len(v)))
    ks=np.arange(2,K+1)
    for lab,v in H.items():
        d=np.polynomial.polynomial.polysub(v,np.convolve(h,h))
        g=transform(shift(d,1,1))
        if lab=='true':
            aux([n,'K22','mixed',max(abs(g-G))])
            aux([n,'K22','split',max(abs(G-pre-add))])
            assert max(abs(g-G))<1e-9
            g=G
        score=abs(g[0])+abs(g[1])/r+np.sqrt(np.cumsum(g[ks]**2))*16/15
        cross=-1 if abs(g[0])>.5 else (1 if abs(g[0])+abs(g[1])/r>.5 else first(score,.5,ks))
        summary([n,'K22',lab,M,a,b,K,score[-1],cross])
        if lab=='true':
            for i,k in enumerate(ks):
                steps([n,'K22',k,G[k],G[k]**2,score[i],pre[k],add[k],mar[k],cc[k],pad(small)[k],pad(big)[k]])
    z=x+((x==0)&(u==0))
    h=np.bincount(z)/M;a=h[0];b=h@np.arange(len(h))
    if a:
        g=transform(shift(np.polynomial.polynomial.polysub(np.bincount(z+z[::-1])/M,np.convolve(h,h)),1,1))
        score=np.sqrt(np.cumsum(g[ks]**2))*16/15
        summary([n,'K22','relabel',M,a,b,K,score[-1],first(score,.5,ks)])

def analyze(n):
    print(n,flush=True)
    ok=base(n)
    m=np.arange(1,n,2,dtype='i')[ok]
    coin=np.zeros(n+1,'b')
    p=pr[pr<n]
    coin[p]=np.random.default_rng(n).integers(0,2,len(p),dtype=np.int8)*2-1
    pp=(om[m]==1)&(om[m[::-1]]==1)
    iid=coin.copy()
    coin[m[pp&(m<n//2)]]=1
    coin[m[pp&(m>n//2)]]=-1
    color=coin.copy()
    for i in range(2,int(om[:n].max())+1):
        v=np.flatnonzero(om[:n]==i)
        color[v]=coin[P[v]]*color[v//P[v]]
    for name in ['W07','W10','K22','K16']:
        if name=='W10' or name=='K22':
            for q in ([3,5] if name=='W10' else [7,11,13]):
                ok[q//2::q]=False;ok[((n-q)% (2*q))//2::q]=False
        if name=='K16':
            ok=base(n)&sf[1:n:2]&sf[n-1:0:-2]
        m=np.arange(1,n,2,dtype='i')[ok];M=len(m)
        assert (m==n-m[::-1]).all()
        x=om[m]-1;y=x[::-1];h=np.bincount(x)/M;z=x+y
        H={'true':np.bincount(z)/M}
        u=1+coin[m]
        for lab,w in [('ban',u),('iid',1+iid[m]),('color',1+color[m]),('nu',1+color[m]*(sf[m]&(x%2==0)))]:
            assert lab=='iid' or not (w*w[::-1])[z==0].any()
            if name=='W07':
                v=1-w
                H[lab]=(np.pad(H['true'],(0,2))+np.convolve(np.bincount(z,v+v[::-1])/M,[-1,1,0])+np.convolve(np.bincount(z,v*v[::-1])/M,[1,-2,1]))
            else:H[lab]=np.bincount(z,w*w[::-1])/M
        # Remove the (0,0) cell by transport against the full composite block.
        cc=z[(x>0)&(y>0)]
        if len(cc)>0 and H['true'][0]*M<=len(cc)+1e-6:
            tmp=H['true'].copy(); tmp[0]=0
            tmp+=H['true'][0]*(2*np.bincount(x[(x>0)&(y>0)],minlength=len(tmp))-np.bincount(cc,minlength=len(tmp)))/len(cc)
            assert min(tmp)>-1e-12
            H['transport']=tmp
        if name=='W07':w07(n,h,H,M,x)
        elif name=='K22':k22(n,m,x,h,H,u)
        else:energy(n,h,H,M,name)
for n in ns:analyze(n)
for n in range(1000,10000,2):
    x=om[1:n:2][base(n)]-1
    w07(n,np.bincount(x)/len(x),{'scan':np.bincount(x+x[::-1])/len(x)},len(x),x,True)

