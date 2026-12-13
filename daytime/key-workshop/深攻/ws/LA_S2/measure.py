"""LA_S2. CPU, run D:/anaconda/python.exe -B measure.py. No external inputs."""
import os
for name in ['OMP_NUM_THREADS','NUMBA_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[name]='1'
import math as m
import csv,time
import numpy as np
from numba import njit
a,d=.25,.79
def ratio(x):
    return m.expm1(-a*x)/m.expm1(-d*x)
beta=(d/a)**2*ratio(1)*ratio(.5)**2
S0=1.3203236316937392
J=1-1.5e-8
def constants(n):
    L=m.log(n)
    v=n
    phi=n
    s=S0
    p=2
    while p*p<=v:
        if not v%p:
            phi-=phi//p
            if p>2:s*=(p-1)/(p-2)
            while not v%p:v//=p
        p+=1
    if v>1:
        phi-=phi//v
        s*=(v-1)/(v-2)
    power=n&(n-1)==0
    K=L*L*m.log(L) if power else m.exp(3*m.log(L)**2)
    q=2**m.floor(m.log2(n/K)) if power else 0
    assert (power and q>=2 and q<=n/K<q*2) or n/K<1
    return L,s,phi,q

@njit
def segment(start,size,primes,fa,fd,L,z):
    left=np.arange(start,start+2*size,2,dtype=np.int64)
    x=np.full(size,L/a)
    y=np.full(size,L/d)
    omega=np.zeros(size,np.int8)
    lam=np.ones(size,np.int8)
    roughsf=np.ones(size,np.int8)
    for h in range(len(primes)):
        p=primes[h]
        if p*p>start+2*size-2:break
        t=max((-start)%p,p*p-start)
        if t%2:t+=p
        for i in range(t//2,size,p):
            x[i]*=fa[h]
            y[i]*=fd[h]
            omega[i]+=1
            if p<=z:roughsf[i]=0
            lam[i]=-lam[i]
            v=left[i]//p
            while v%p==0:
                roughsf[i]=0
                lam[i]=-lam[i]
                v//=p
            left[i]=v
    for i in range(size):
        if left[i]>1:
            t=m.log(left[i])/L
            x[i]*=-m.expm1(-a*t)
            y[i]*=-m.expm1(-d*t)
            omega[i]+=1
            lam[i]=-lam[i]
            if left[i]<=z:roughsf[i]=0
    return x,y,omega,lam,roughsf,left

@njit
def win(x):
    t=2e8*x-1
    if t<=0:return 0.
    if t>=1:return 1.
    v=m.exp(-1/t)
    return v/(v+m.exp(-1/(1-t)))

models=['true','ind','U','V','lambda','reflect','R8','R16','R64','R1jet','I16']
@njit
def measure(n,ps,fa,fd,L,z,q,M):
    np.random.seed(33628+n)
    groups=np.zeros((M,2,max(q//2,1)))
    vals=np.zeros((M,2,5))
    D=np.zeros(2)
    t=np.ones((M,2))
    count=0
    for start in range(1,n//2,65536):
        size=min(32768,(n//2-start+1)//2)
        left=segment(start,size,ps,fa,fd,L,z)
        right=segment(n-start-2*(size-1),size,ps,fa,fd,L,z)
        chunk=np.zeros_like(vals)
        for i in range(size):
            j=size-1-i
            b=start+2*i
            if b==1 or (not q and m.gcd(n,b)!=1):continue
            count+=2
            w=win(b/n)
            l=left[2][i]
            r=right[2][j]
            pl=left[5][i]==b
            pr=right[5][j]==n-b
            pp=pl and pr
            edge=l>=2 and r>=2 and left[4][i] and right[4][j]
            if M>1:
                t[1,0]=2*np.random.randint(2) if pl else 1
                t[1,1]=2*np.random.randint(2) if pr else 1
                t[2,0]=t[1,0]
                t[2,1]=2-t[1,0] if pp else t[1,1]
                t[3,0]=t[2,0] if pp else 1
                t[3,1]=t[2,1] if pp else 1
                t[4,0]=1+left[3][i]
                t[4,1]=1+right[3][j]
                t[5,0]=t[5,1]=1-left[3][i]*right[3][j]
                rnd=np.random.random() if edge else 1.
                for h in range(6,10):
                    k=8 if h==6 else 16 if h==7 else 64 if h==8 else 4096
                    ok=edge and (h!=9 or min(l,r)>=3)
                    t[h,0]=t[h,1]=(k if rnd<1./k else 0) if ok else 1
                t[10,0]=t[7,0]
                t[10,1]=16*(np.random.random()<1/16) if edge else 1
            u=(b%q)//2 if q else 0
            v=q//2-1-u if q else 0
            for h in range(M):
                for k in range(2):
                    x=w*(left[0][i] if k==0 else left[1][i])*t[h,0]
                    y=w*(right[0][j] if k==0 else right[1][j])*t[h,1]
                    groups[h,k,u]+=x
                    groups[h,k,v]+=y
                    chunk[h,k,0]+=2*x*y
                    chunk[h,k,1]+=2*x*y*pp
                    chunk[h,k,2]+=2*x*y*edge
                    chunk[h,k,3]+=x*x+y*y
                    chunk[h,k,4]+=x+y
                    if h==0:D[k]+=2*(x-w)*(y-w)
        vals+=chunk
    return groups,vals,D,count

def primes(n):
    tt=np.ones(n+1,bool)
    tt[:3]=False
    tt[4::2]=False
    for p in range(3,m.isqrt(n)+1,2):
        if tt[p]:tt[p*p::p]=False
    return np.flatnonzero(tt)
ps0=primes(33000)
cols='N model q S B target Qa Qd La Ld Ha Hd T H margin m42 m17 Tpp E Eedge Ua Ud Pa Pd Da Dd'.split()
def rows(n,full=True):
    L,s,phi,q=constants(n)
    z=m.exp(.35*L**.8)
    ps=ps0[:np.searchsorted(ps0,m.isqrt(n),side='right')]
    fac=np.log(ps)/L
    names=models if full else models[:1]
    g,v,D,u=measure(n,ps,-np.expm1(-a*fac),-np.expm1(-d*fac),L,z,q,len(names))
    assert u==phi-2
    low=(g*g[:,:,::-1]).sum(axis=2)*(q/n)/(s*n) if q else np.zeros_like(g[:,:,0])
    princ=v[:,:,4]**2/(s*n*phi)
    v/=s*n
    D/=s*n
    B=J**2*n/(phi*s)
    target=.30-(1-beta)*B
    for i,name in enumerate(names):
        Q=v[i,:,0]
        H=Q-low[i]
        T,pp,neg=(v[i,0,:3]-beta*v[i,1,:3])
        h=H[0]-beta*H[1]
        assert neg<1e-12
        yield [n,name,q,s,B,target,*Q,*low[i],*H,T,h,h-target,h+.42,h+.17,pp,pp-T,-neg,*v[i,:,3],*princ[i],*(D if i==0 else ('',''))]

def run(fn,ns,full):
    start=time.time()
    with open(fn,'w',newline='') as fh:
        out=csv.writer(fh)
        out.writerow(cols)
        for n in ns:
            rr=list(rows(n,full))
            out.writerows(rr)
            if full or n%2048==0:
                fh.flush()
                print(n,round(time.time()-start,1),*[round(row[13],5) for row in rr],flush=True)

if __name__=='__main__':
    run('nodes.csv',[2**k for k in range(14,31)]+[30030,510510,8168160,38798760,223092870,446185740,10**8,10**9,998244354,999999998],True)
    run('scan.csv',range(1024,32769,2),False)
