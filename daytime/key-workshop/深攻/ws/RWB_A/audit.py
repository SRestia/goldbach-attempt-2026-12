import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'): os.environ[k]='1'
import numpy as np, csv, math, sys
from scipy.fft import fft,ifft,rfft,irfft
W=.1+.7j
def sieve(x):
    o=np.zeros(x+1,np.int8)
    sf=np.ones(x+1,bool)
    sp=np.zeros(x+1,np.int32)
    for p in range(2,x+1):
        if o[p]:continue
        sp[p::p]=p
        d=p
        while d<=x:
            o[d::d]+=1
            d*=p
        sf[p*p::p*p]=False
    return o,sf,sp,np.flatnonzero(o==1)
def hist(x,o):
    f=o[1:x:2].copy()
    f[1::3]=0
    f[2::5]=0
    a=[rfft((f==k).astype(float),x) for k in range(1,int(f.max())+1)]
    d=len(a)
    h=np.empty((x//2,d*2-1),np.int32)
    for j in range(2*d-1):
        s=sum((2 if k!=j-k else 1)*a[k]*a[j-k] for k in range(max(0,j+1-d),j//2+1))
        g=irfft(s,x)[:x//2]
        assert np.max(abs(g-g.round()))<1e-5
        h[:,j]=g.round()
    return h
def energy(h,info=False,ns=None,prefix=None):
    h=np.atleast_2d(h).astype(float)
    B=h.sum(1)
    h=h/B[:,None]
    d=h.shape[1]
    coeff=h@np.array([[math.comb(i,j) for j in range(d)] for i in range(d)],float)
    a=coeff[:,1]
    b=coeff[:,2]-a*a/2
    prev=0.
    g=np.ones(len(B))
    E=0.
    if ns is not None:
        s=1.25
        order=np.floor(2*np.log(ns)/np.log(7))
        logM=np.log(ns/B*(order+a+2*s*abs(b)))+a*s+s*s*abs(b)+prefix[ns]
        raw=(logM+np.log(4))/np.log(s)
        K=np.ceil(raw).astype(int)
        partial=0.
    # F'=exp(at+bt^2)(G'+(a+2bt)G), coefficient recurrence via exp(-at-bt^2)
    vals=[g]
    for j in range(1,1+(max(96,int(K.max())) if ns is not None else 96)):
        tmp=(-a*g-2*b*prev)/j
        vals.append(tmp)
        prev,g=g,tmp
        if j>=3:
            u=sum(vals[j-i]*coeff[:,i] for i in range(min(j+1,d)))
            if j<=96:E=E+(j*u)**2
            if ns is not None:partial=partial+np.where(j<=K,(j*u)**2,0)
    if ns is not None:return E,partial,K,abs(raw-raw.round())
    if info:
        t=np.exp(2j*np.pi*np.arange(1024)/1024)
        z=1+t
        F=np.polynomial.polynomial.polyval(z,h[0])
        Fp=np.polynomial.polynomial.polyval(z,h[0,1:]*np.arange(1,d))
        val=np.mean(abs(np.exp(-a*t-b*t*t)*(Fp-(a+2*b*t)*F))**2)
        assert abs(E[0]-val)<1e-8, (E,val)
    return E
def kernels(x,p,z):
    t=.12/np.log(x)
    y=x**.375
    b=np.ones(x,dtype=type(z))
    b[:2]=0
    for q,v in zip(p,-np.expm1(-z*t*np.log(p))):
        b[q::q]*=v
    mu=np.ones(int(y)+1)
    for q in p:
        if q>y:break
        mu[q::q]*=-1
        mu[q*q::q*q]=0
    u=np.zeros_like(b)
    for d in range(1,len(mu)):
        if mu[d]:u[d::d]+=mu[d]*(d**(-z*t)-y**(-z*t))
    u[1]=0
    return b,b-u
def norm(x,p,n):
    q=p[1:].astype(float)
    h=np.full(x//2+1,2*np.prod(1-1/(q-1)**2))
    for q in p[1:]:
        if 2*q>x:break
        h[q::q]*=(q-1)/(q-2)
    return (n-3)*(.12/np.log(x))**2*h[n//2]
def conv(f,n):
    if np.iscomplexobj(f):
        a=fft(f,2*len(f))
        a*=a
        return ifft(a,overwrite_x=True)[n]
    a=rfft(f,2*len(f))
    a*=a
    return irfft(a,overwrite_x=True)[n]
lim=np.array([.20,.14,.08,.08])
def ratios(a,c,b,d):
    er=np.array([abs(a-1),abs(c),abs(b-W**2),abs(d)])
    return np.maximum.reduce(er.T/lim,axis=-1)
def scan(jmax):
    x=2**jmax
    o,sf,sp,p0=sieve(x)
    h=hist(x,o)
    prefix=np.zeros(x+1)
    primes=p0[p0>=7]
    prefix[primes]=-np.log1p(-2.25**2/primes)
    np.cumsum(prefix,out=prefix)
    out=open('scan.csv','w',newline='')
    writer=csv.writer(out)
    writer.writerow(['start','end','count','metric','Nmax','max','fail','tolerance'])
    for j in range(10,jmax+1):
        x=2**j
        p=p0[p0<x]
        n=np.arange(max(1000,x//2+2),x+1,2)
        base=norm(x,p,n)
        def rec(name,v,limit):
            idx=v.argmax()
            writer.writerow([n[0],n[-1],len(n),name,n[idx],v[idx],np.count_nonzero(v>limit),limit])
            return n[idx]
        E,partial,K,dist=(np.concatenate(v) for v in zip(*(energy(h[u//2-1],ns=u,prefix=prefix) for u in np.array_split(n,len(n)//16384+1))))
        rec('H01',partial,15/16)
        print('K range, min rounding distance, max |E96-H|',int(K.min()),int(K.max()),dist.min(),abs(partial-E).max())
        best=rec('E01',E,15/16)
        m=np.arange(2,best-1)
        m=m[np.gcd(m*(best-m),30)==1]
        assert np.array_equal(h[best//2-1],np.bincount(o[m]+o[best-m]-2,minlength=h.shape[1]))
        energy(h[best//2-1],True)
        vals=[]
        for i,z in enumerate([1.,W]):
            b,v=kernels(x,p,z)
            Z=conv(b,n)/base
            c=conv(v,n)/base
            a=Z-c
            vals.extend([a,c])
            for label,r,limit in [('A',abs(a-z*z),lim[2*i]),('C',abs(c),lim[2*i+1]),('Z',abs(Z-z*z),.15)]:
                N=rec(label+('1' if i==0 else 'w'),r,limit)
                k=np.searchsorted(n,N)
                for f,ref in [(b,Z),(v,c)]:
                    direct=np.dot(f[2:N-1],f[N-2:1:-1])/base[k]
                    assert abs(direct-ref[k])<1e-8
            del b,v
        R=ratios(*vals)
        bw=rec('P05',R,1)
        print(j,best,E.max(),bw,R.max(),flush=True)
        out.flush()
    out.close()
if __name__=='__main__' and sys.argv[1]=='scan':scan(int(sys.argv[2]))
def controls(ns):
    o,sf,sp,p0=sieve(2**((max(ns)-1).bit_length()))
    with open('controls.csv','w',newline='') as file:
        wr=csv.writer(file)
        wr.writerow(['N','model','edges_or_mass','E01','ratio05','A1','C1','Aw_re','Aw_im','Cw_re','Cw_im','Z1','PP01','PP05'])
        for n in ns:
            x=2**((n-1).bit_length())
            p=p0[p0<x]
            base=norm(x,p,n)
            m=np.arange(2,n//2+1,dtype=np.int32)
            r=n-m
            mult=np.where(m==r,1.,2.)
            a=o[m]; b=o[r]
            pair=(a==1)&(b==1)
            wheel=(np.gcd(m,30)==1)&(np.gcd(r,30)==1)
            kernels05=[]
            for z in [1.,W]:
                f,v=kernels(x,p,z)
                vv=v[m]*v[r]
                kernels05.extend([(f[m]*f[r]-vv)/base,vv/base])
                del f,v
            def record(label,u,size=0):
                wt=mult*u
                h=np.bincount((a+b-2)[wheel],wt[wheel])
                E=energy(h,True)[0]
                A,C,B,D=[np.dot(wt,f) for f in kernels05]
                ratio=ratios(A,C,B,D)
                wr.writerow([n,label,size,E,ratio,A,C,B.real,B.imag,D.real,D.imag,A+C,h[0],wt[pair].sum()])
                if label in ['true','broad90+','prefix+']:print(n,label,size,E,ratio,flush=True)
            record('true',1)
            rng=np.random.default_rng(n)
            sx=np.where(a==1,2*rng.integers(2,size=len(m)),1)
            sy=np.where(b==1,2*rng.integers(2,size=len(m)),1)
            sy[m==r]=sx[m==r]
            record('iid',sx*sy)
            record('U',np.where(pair,0,sx*sy))
            record('V0',1.-pair)
            record('V2',1.+pair)
            record('Selberg',2*(a%2==0))
            record('reflection',2*((a+b)%2==1))
            good=sf[m]&sf[r]&(np.gcd(m,n)==1)&(m<r)
            idx=np.flatnonzero(good&(a==2)&(b==2))
            l=m[idx]//sp[m[idx]]; h=r[idx]//sp[r[idx]]
            cut=int(n**.25)
            chosen=(l<=cut)&(h<=cut)&(sp[m[idx]]>int(n**(1/3)))&(sp[r[idx]]>int(n**(1/3)))
            key=(l*(cut+1)+h)*2+wheel[idx]
            s=np.zeros(len(m))
            tt=np.flatnonzero(chosen)
            tt=tt[np.argsort(key[tt],kind='stable')]
            ks=key[tt]
            for block in np.split(tt,np.flatnonzero(ks[1:]!=ks[:-1])+1):
                take=len(block)//2*2
                s[idx[block[:take]]]=rng.permutation(np.tile([1.,-1.],take//2))
            for label,amp in [('OMS',.5),('broad50',.5),('broad90',.9)]:
                if label!='OMS' and label!='broad90':s[idx]=rng.choice([1.,-1.],size=len(idx))
                for sign,name in [(1,'+'),(-1,'-')]:
                    record(label+name,(1+amp*s)*(1+sign*amp*s),int(np.dot(s,s)))
            # Prefix labels from primes 7,11,13; per-label exact row/column repair.
            pref=np.ones(n+1,dtype=np.int32)
            for q in (7,11,13):pref[q::q]*=q
            L=pref[m]; R=pref[r]
            # use residual layers 2..4 on both sides
            i=a-o[L]; j=b-o[R]
            ids=np.flatnonzero(good&wheel&(i>=2)&(i<=4)&(j>=2)&(j<=4))
            key=L[ids]*1100+R[ids]
            change=np.zeros(len(m))
            vv=np.outer([1,-2,1],[1,-2,1]).ravel()
            for k in np.unique(key):
                t=ids[key==k]; cell=(i[t]-2)*3+j[t]-2
                ct=np.bincount(cell,minlength=9)
                if not ct.min():continue
                amp=.5*np.min(ct/abs(vv))
                change[t]=amp*vv[cell]/ct[cell]
                assert np.max(abs(np.bincount(cell,change[t])-amp*vv))<1e-7
            for sign,name in [(1,'+'),(-1,'-')]:record('prefix'+name,1+sign*change,abs(change).sum())
            file.flush()
if __name__=='__main__' and sys.argv[1]=='controls':
    controls([2310,2936,60060,1000000,1021020,1048576,3063060,4025222,4194304,8388608])
