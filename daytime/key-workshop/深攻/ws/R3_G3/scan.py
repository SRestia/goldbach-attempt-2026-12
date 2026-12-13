"""G3 first block. Run with -B, OMP_NUM_THREADS=1. No zero tables."""
import os
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS']:
    os.environ[key]='1'
from math import log,exp,gcd,pi,sqrt
import csv, random
import numpy as np
from numba import njit

@njit
def sieve(n):
    sp=np.zeros(n+1,np.uint16)
    mu=np.zeros(n+1,np.int8)
    mu[1]=1
    for i in range(2,int(sqrt(n))+1):
        if not sp[i]:
            for t in range(i*i,n+1,i):
                if sp[t]==0: sp[t]=i
    for i in range(2,n+1):
        p=int(sp[i])
        if p==0: mu[i]=-1
        elif (i//p)%p: mu[i]=-mu[i//p]
    return sp,mu

def factors(n):
    f=[]
    p=2
    while p*p<=n:
        if n%p==0:
            a=1
            while n%p==0: a*=p; n//=p
            f.append((p,a))
        p+=1
    if n>1:f.append((n,n))
    return np.array(f,np.int64)

def constants(n,f):
    S=2*.6601618158468696
    phi=n
    for p,b in f:
        phi=phi//p*(p-1)
        if p>2:S*=(p-1)/(p-2)
    return S,phi

@njit
def rough(r,z,sp):
    return (sp[r]==0 and r>z) or sp[r]>z

@njit
def unit(r,f):
    for p,b in f:
        if r%p==0:return False
    return True

@njit
def aa(n,r,z,sp,mu,f):
    if r<=n//2 or r>=n or not mu[r] or not rough(r,z,sp) or not unit(r,f):return 0.
    return .5*mu[r]

@njit
def update(state,j,m,b):
    # m increases. Store sums weighted by m_old/m and log(m/m_old).
    if b==0:return
    x,y,d,old,s=state[j]
    if old:
        fac=old/m
        y=fac*(y-x*log(fac)); x*=fac
    d+=b*(b+2*(x+y))
    state[j,0]=x+b;state[j,1]=y;state[j,2]=d;state[j,3]=m;state[j,4]=s+b

@njit
def norms(st):
    return np.sqrt(np.maximum(0.,pi/2*st[:,2]))

@njit
def powerbase(m,sp):
    p=int(sp[m])
    if not p:return m
    while m%p==0:m//=p
    if m==1:return p
    return 0

@njit
def mainstats(n,f,phi,S,sp,mu):
    L=log(n); z=exp(.35*L**.8)
    avg=0.; plus=0.
    for r in range((n//2+1)|1,n,2):
        avg+=aa(n,r,z,sp,mu,f)
        if sp[r]==0:plus+=.5*log(r)*log(n/r)*(n/r)**.25/n
    avg/=phi
    st=np.zeros((3,5))
    raw=0.
    for m in range(2,n):
        p=powerbase(m,sp)
        if not p:continue
        a=aa(n,n-m,z,sp,mu,f)
        b=-log(p)*log(n/m)*(n/m)**.25/n
        if m==p and m<n//2:
            raw+=.5*log(p)*mu[n-m]*rough(n-m,z,sp)
            update(st,0,m,b*.5*mu[n-m]*rough(n-m,z,sp))
        if n%p:
            update(st,1,m,b*(a-avg))
            update(st,2,m,b*(a-avg))
        else:
            for l,h in f:
                if l!=p:continue
                d=n//h
                if d==1:break
                s=0.
                for r in range((-m)%d,n,d):
                    s+=aa(n,r,z,sp,mu,f)
                update(st,2,m,b*(s/(h-h//l)-avg))
    # causal norm over x <= log(n/2), subtract exact tail
    x,y,d,old,s=st[2]
    if old:
        y=(2/old)*(y+x*log(old/2));x*=2/old
    cut=sqrt(max(0.,pi/2*(d-x*x-2*x*y-2*y*y)))
    a=aa(n,n-1,z,sp,mu,f)
    ce=a/2-avg; co=a/2
    arch=sqrt(pi/2)*L*n**(-.75)*(4/3)*(abs(ce)*4*2**(-.25)+abs(co)*.8*2**(-1.25))
    R=norms(st)*L/S
    return (R[0],R[1],R[2],cut*L/S,arch*L/S,max(0.,cut-arch)*L/S,abs(st[0,4])*L/S,2*raw*L/S/n,plus,avg)

@njit
def controls(n,f,S,sp,mu):
    np.random.seed(n)
    L=log(n);z=exp(.35*L**.8);z0=exp(sqrt(L));V=1.
    for p in range(2,int(z0)+1):
        if not sp[p]:V*=1-1/p
    col=np.ones(n,np.int8)
    for p in range(2,n):
        if not sp[p]:
            if p==n//2:col[p]=-1
            elif p>n//2 and n-p>=2 and not sp[n-p]:col[p]=-col[n-p]
            else:col[p]=2*np.random.randint(2)-1
    st=np.zeros((6,5))
    for m in range(1,n//2):
        r=n-m
        if not rough(r,z,sp) or not mu[r]:continue
        b=-log(n/m)*(n/m)**.25/(2*n)
        if rough(m,z0,sp):update(st,3,m,b*(mu[r]+mu[r]**2*rough(r,z0,sp))/V)
        v=m;lam=1
        while v>1:
            p=int(sp[v]) or v
            v//=p;lam=-lam
        update(st,4,m,b*mu[r]*(1+lam))
        if m<2 or sp[m]:continue
        b*=log(m)
        v=r;c=1
        while v>1:
            p=int(sp[v]) or v
            v//=p;c*=col[p]
        update(st,0,m,b*mu[r]*2*np.random.randint(2))
        update(st,1,m,b*mu[r]*(1+col[m]))
        update(st,2,m,b*(mu[r]-c*(1-mu[r]))*(1+col[m]))
        update(st,5,m,b*(mu[r]+1))
    return norms(st)*L/S

def run():
    groups={'dense':range(1000000,1002048,2),'pow2':[2**k for k in range(20,27)],
            'prim17':[510510*i for i in [2,3,4,5,7,8,11,13,16,17,23,29,31,41,53,64,97,127]],
            'prim19':[9699690*i for i in range(1,7)]}
    rng=random.Random(3203)
    groups['other']=[2*i for i in rng.sample(range(502000,2000000),256)]
    sp,mu=sieve(max(max(g) for g in groups.values()))
    with open('scan.csv','w',newline='') as out,open('controls.csv','w',newline='') as c:
        wr=csv.writer(out); wc=csv.writer(c)
        wr.writerow('group N S prime centered primitive cut arch lower abs_t0 B0_M plus_t0 avg'.split())
        wc.writerow('N prime half U_left U_double HA2 Selberg reflection'.split())
        for g,nums in groups.items():
            rows=[]
            for n in nums:
                f=factors(n); S,phi=constants(n,f)
                row=[g,n,S,*mainstats(n,f,phi,S,sp,mu)]
                rows.append(row);wr.writerow(row)
            for k in (3,4,8):
                print(g,k,max(rows,key=lambda a:a[k]),flush=True)
            for n in sorted(set(([r[1] for r in rows] if g in ('pow2','prim19') else [])+[max(rows,key=lambda a:a[k])[1] for k in (3,4,8)])):
                f=factors(n);S,phi=constants(n,f)
                wc.writerow([n,next(r[3] for r in rows if r[1]==n),*controls(n,f,S,sp,mu)])
            out.flush();c.flush()
if __name__=='__main__':run()
