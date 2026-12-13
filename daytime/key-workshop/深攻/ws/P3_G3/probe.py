"""Offline, single-threaded G3 test. Run with python -B probe.py."""
import os
for var in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[var] = '1'
import csv
import math as mt
import time
import numpy as np
from numba import njit

@njit
def color(p, seed):
    x = np.uint64(p) + np.uint64(seed)*np.uint64(0x9e3779b97f4a7c15)
    x = (x ^ (x >> 30))*np.uint64(0xbf58476d1ce4e5b9)
    x = (x ^ (x >> 27))*np.uint64(0x94d049bb133111eb)
    return 1-2*int((x ^ (x >> 31)) & np.uint64(1))

@njit(inline='always')
def push(a, y, x, v):
    # Increasing x=m/N. v=-log x. y already includes the one-sided kernel at zero.
    a[0] += y
    a[1] += y*y + 2*y*((1-v)*a[2]+a[3])/x
    a[2] += x*y
    a[3] += x*y*v

@njit
def sieve(n, ps, z, z0, inv):
    half=n//2
    assert n%4==0 and z0>=z
    # Odd m paired with odd r. Each segment is processed in increasing m.
    bsize=131072
    acc=np.zeros((9,4))
    blocks=np.zeros((6,17))
    allnorm=np.zeros((6,17,4))
    hv=np.zeros(17)
    factors=np.zeros((bsize,8),np.int32)
    values=np.zeros(6)
    totalA=plus=pairs=0.
    powers=np.zeros(40000,np.int64)
    bases=np.zeros(40000,np.int64)
    cnt=0
    for p in ps:
        if p==2 or n%p==0: continue
        k=p*p
        while k<n:
            powers[cnt]=k
            bases[cnt]=p
            cnt+=1
            k*=p
    order=np.argsort(powers[:cnt])
    a1,a2=0,cnt-1
    for lo in range(1,half,2*bsize):
        size=min(bsize,(half-lo+1)//2)
        rem=np.arange(n-lo,n-lo-2*size,-2,dtype=np.int32)
        nf=np.zeros(size,np.int8)
        sm=np.zeros(size,np.int32)
        mr=np.arange(lo,lo+2*size,2,dtype=np.int32)
        li=np.ones(size,np.int8)
        sr=np.zeros(size,np.int32)
        unit=np.ones(size,np.bool_)
        for p in ps:
            if p==2: continue
            # least factors (primes themselves are left unmarked)
            start=(-lo*((p+1)//2))%p
            for i in range(max(start,0),size,p):
                m=lo+2*i
                if m>p and sm[i]==0: sm[i]=p
                if n%p==0: unit[i]=False
                while mr[i]%p==0:
                    mr[i]//=p
                    li[i]=-li[i]
            start=((n-lo)*((p+1)//2))%p
            for i in range(start,size,p):
                if sr[i]==0: sr[i]=p
                if nf[i]<0: continue
                if p<=z or rem[i]%(p*p)==0:
                    nf[i]=-1
                else:
                    factors[i,nf[i]]=p
                    nf[i]+=1
                    rem[i]//=p
        for i in range(size):
            m=lo+2*i
            r=n-m
            prime=m>1 and sm[i]==0
            lam=mt.log(m) if prime and unit[i] else 0.
            if a1<cnt and powers[order[a1]]==m:
                lam=mt.log(bases[order[a1]])
                a1+=1
            lam2=mt.log(r) if sr[i]==0 and unit[i] else 0.
            if a2>=0 and powers[order[a2]]==r:
                lam2=mt.log(bases[order[a2]])
                a2-=1
            if lam2:
                x2=r/n
                v2=-mt.log(x2)
                y2=lam2*mt.exp(v2*.25)*v2
                # for decreasing x use x'=1/x instead
                push(acc[7],y2,1/x2,-v2)
                if sr[i]==0: plus+=.5*y2
            if not lam and nf[i]<0: continue
            x=m/n
            v=-mt.log(x)
            ker=mt.exp(v*.25)*v
            if lam:
                push(acc[6],lam*ker,x,v)
                push(acc[8],(1+(.5*(1-2*((nf[i]+int(rem[i]>1))%2)) if nf[i]>=0 else 0))*lam*ker,x,v)
            if nf[i]<0: continue
            k=int(nf[i])
            if rem[i]>1:
                factors[i,k]=rem[i]
                k+=1
            mu=1-2*(k%2)
            if unit[i]: totalA+=0.5*mu
            if lam:
                y=.5*mu*lam*ker
                push(acc[5],y,x,v)
            ha=(sm[i]==0 and m>z0) or m==1 or sm[i]>z0
            lm=li[i] if mr[i]==1 else -li[i]
            if not prime and not ha and lm==-1: continue
            if prime:
                cu=color(m,n)
                ci=color(m,n+1)
                u=ind=1
                for j in range(k):
                    p=factors[i,j]
                    u*=color(p,n)
                    ind*=color(p,n+1)
                if k==1:
                    u=-cu
                    assert (1+u)*(1+cu)==0
                    pairs+=mt.log(m)
                w=mt.log(m)
                values[0]=mu*w
                values[1]=(1+cu)*w*(1-(1+u)*(1-mu))
                values[2]=w
                values[4]=(1+ci)*w*(1-(1+ind)*(1-mu))
            else:
                values[:]=0.
            values[3]=(mu+(1 if sr[i]==0 or sr[i]>z0 else 0))*inv if ha else 0.
            values[5]=mu*(1+lm)
            for j in range(5):
                if values[j]: push(acc[j],.5*ker*values[j],x,v)
            lr=mt.log(r)
            hv[:]=0
            for mask in range(1<<k):
                d=1
                sign=1
                for j in range(k):
                    if mask & (1<<j):
                        sign=-sign
                        d*=factors[i,j]
                t=.5-mt.log(d)/lr
                s=16*t-1
                if s<=0: continue
                if s<1: t/=1+mt.exp(min(700.,1/s-1/(1-s)))
                jj=0
                while d>=2:
                    d//=2
                    jj+=1
                hv[jj]+=sign*t
            for jj in range(17):
                if hv[jj]:
                    for j in range(6):
                        val=values[j]*hv[jj]
                        if val:
                            blocks[j,jj]+=val
                            push(allnorm[j,jj],val*ker,x,v)
        # end segment
    assert a1==a2+1
    return acc,blocks,totalA,plus,pairs,allnorm

def case(n,primes):
    L=mt.log(n)
    z=int(mt.exp(.35*L**.8))
    z0=int(mt.exp(mt.sqrt(L)))
    inv=1/np.prod(1-1./primes[primes<=z0])
    S=2*.6601618158468696
    phi=n
    tmp=n
    ps=primes[primes<=mt.isqrt(n)]
    for p in ps:
        if tmp%p==0:
            phi=phi//p*(p-1)
            if p>2: S*=(p-1)/(p-2)
            while tmp%p==0: tmp//=p
    if tmp>1:
        phi=phi//tmp*(tmp-1)
        S*=(tmp-1)/(tmp-2)
    M=S*n/(2*L)
    acc,blocks,totalA,plus,pairs,allnorm=sieve(n,ps,z,z0,inv)
    def cross(a,b):
        return a[2]*(b[2]+b[3])+a[3]*b[2]
    a,b,c,d=acc[5:]
    alpha=totalA/phi
    ca=(d[1]-a[1]-b[1])/2+cross(a,c)
    cb=b[1]+c[1]+2*cross(b,c)
    norm2=a[1]-2*alpha*ca+alpha**2*cb
    fac=mt.sqrt(mt.pi/2)*L/S/n
    out=dict(N=n,z=z,z0=z0,S=S,alpha=alpha,plus=plus/n,plus_proj=(plus+alpha*(b[0]+c[0]))/n,
             minus=-a[0]/n,minus_proj=(-a[0]+alpha*(b[0]+c[0]))/n,
             Qlam=fac*mt.sqrt(a[1]),Qproj=fac*mt.sqrt(norm2),pair=pairs/M)
    for j,name in enumerate(['true','U','Li','HA2','iid','rawLi']):
        if j<5: assert abs(acc[j,1]-allnorm[j,0,1])<1.e-10*max(acc[j,1],1)
        out['Q_'+name]=fac*mt.sqrt(allnorm[j,0,1])
        out['Qsum_'+name]=fac*np.sqrt(allnorm[j,:,1]).sum()
        out['B0_'+name]=blocks[j,0]/M
        out['D_'+name]=abs(blocks[j]).sum()/M
    return out

if __name__=='__main__':
    prime=np.ones(32769,bool)
    prime[:2]=False
    for p in range(2,182):
        if prime[p]: prime[p*p::p]=False
    primes=np.flatnonzero(prime)
    with open('samples.csv','w',newline='') as f:
        for i,n in enumerate([2**k for k in range(20,31)]+[2042040,19399380,446185740]):
            now=time.time()
            row=case(n,primes)
            if i==0:
                wr=csv.DictWriter(f,fieldnames=row)
                wr.writeheader()
            wr.writerow(row)
            f.flush()
            print(n,round(time.time()-now,2),*[round(row[key],6) for key in ('Q_true','Qproj','Qsum_true','D_true','Q_U','Q_Li','Q_HA2','Q_iid','Q_rawLi')],flush=True)
