"""P2W02. Run with python -B. Y is a kernel contraction, never T(0)-derived."""
import os
for env in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[env]='1'
import csv, math, time
import numpy as np
from numpy.polynomial.legendre import leggauss

r=1/8
x=(1-r)/math.sqrt(r)
h=2*math.atan(x/2)/math.pi
def rule(k):
    t,w=leggauss(k)
    # theta = theta_max*(1-u^2), absorbs the square root endpoint
    u=(t+1)/2
    y=x/np.tan((1-u*u)*(math.pi*h/2))
    s=(2/(y+np.sqrt(y*y-4)))**2
    return 0.5*(r+s)/(1+r*s), w*u
z1,w1=rule(96)
z2,w2=rule(192)
z=np.r_[z1,z2,0.,.5]
def rms(v):
    return np.sqrt(w1@v[:len(z1)]**2), np.sqrt(w2@v[len(z1):]**2)

def factors(lo,hi):
    a=np.arange(lo,hi+1,dtype=np.int32)
    j=np.zeros(a.size,np.int8)
    sign=np.ones_like(j)
    rng=np.random.default_rng(73019+hi)
    primes=np.ones(math.isqrt(hi)+1,bool)
    for p in range(2,primes.size):
        if not primes[p]:continue
        primes[p*p::p]=False
        b=2*rng.integers(2)-1
        d=p
        while d<=hi:
            s=slice(-lo%d,None,d)
            j[s]+=1
            a[s]//=p
            if b<0:sign[s]*=-1
            d*=p
    # The largest residual prime of a composite is below the window.
    j+=a>1
    colors=2*rng.integers(2,size=hi//2+1,dtype=np.int8)-1
    colors[1]=1
    a[j==1]=1
    sign*=colors[a]
    return j-1,sign

def matrices(n,lo,N,Q):
    phi=np.arange(Q+1)
    mu=np.ones_like(phi)
    for d in range(2,Q+1):
        if phi[d]==d:
            phi[d::d]-=phi[d::d]//d
            mu[d::d]*=-1
            mu[d*d::d*d]=0
    U=np.zeros((Q,Q))
    G=np.zeros_like(U)
    C=np.zeros_like(U)
    for d in range(1,Q+1):
        U[d-1::d,d-1]=d*mu[1:Q//d+1]
        for e in range(1,d+1):
            g=math.gcd(d,e)
            l=d*e//g
            G[d-1,e-1]=G[e-1,d-1]=(N+l-1-(-lo%l))//l
            if n%g==0:
                first=d*((n//g*pow(d//g,-1,e//g))%(e//g))
                C[d-1,e-1]=C[e-1,d-1]=(N+l-1-((first-lo)%l))//l
    cn=U[:,n%np.arange(1,Q+1)==0].sum(axis=1)
    return U/phi[1:,None],cn,G,C

def run(n,j,chi):
    N=len(j)
    L=math.log(n)
    lo=(n-N+1)//2
    Q=int(round(N**(1/3)))
    if Q**3>N:Q-=1
    assert Q**3<=N<(Q+1)**3 and Q<lo
    V,cn,G,C=matrices(n,lo,N,Q)
    K=int(j.max())+1
    rng=np.random.default_rng(n)
    prime=j==0
    ix=np.flatnonzero(prime)
    assert ix.size>0
    half=2*rng.integers(2,size=ix.size,dtype=np.int8)-1
    oriented=np.zeros(N,np.int8)
    oriented[ix]=half
    left=ix[(ix<N//2)&prime[N-1-ix]]
    oriented[N-1-left]=-oriented[left]
    if prime[N//2]:oriented[N//2]=-1
    assert not np.any((oriented>0)&(oriented[::-1]>0))
    labels=np.where(chi>0,j,j+K).astype(np.int16)
    labels[ix]=2*K+(half>0).astype(np.int16)+2*(oriented[ix]>0).astype(np.int16)
    D=2*K+4
    # E has one indicator column per factor/color class. Work in raw counts.
    B=np.empty((Q,D))
    Br=np.empty_like(B)
    for d in range(1,Q+1):
        B[d-1]=np.bincount(labels[-lo%d::d],minlength=D)
        Br[d-1]=np.bincount(labels[::-1][-lo%d::d],minlength=D)
    ER=np.bincount(D*labels+labels[::-1],minlength=D*D).reshape(D,D).astype(float)
    F=np.zeros_like(ER)
    err=0
    for t in (1,-1):
        gram=(G+t*C)/2
        b=(B+t*Br)/2
        eig,v=np.linalg.eigh(gram)
        keep=eig>1e-6
        assert eig.min()>-1e-6 and min(eig[keep])>1e-4
        sol=v[:,keep]@((v[:,keep].T@b)/eig[keep,None])
        err=max(err,np.max(abs(gram@sol-b)))
        F+=t*b.T@sol
    assert err<1e-5
    kernel=(ER-F)/N
    assert np.max(abs(kernel.sum(0)))<1e-10
    # Formula (5): product over p^a||m of sum_{i<=a}g_z(p^i) is z^Omega.
    # The low divisor vector and the constant vector vanish in the kernel.
    # Thus its input after division by z is c(m)*z^(Omega-1)-1.
    # For true primes it is identically 0. Never use the missing constant term.
    Hbase=V@B/N
    for model in ['true','ban','half','color']:
        c=np.ones(D)
        if model=='color': c[:K]=2; c[K:2*K]=0
        if model in ('ban','color'): c[2*K:]=[0,0,2,2]
        if model=='half': c[2*K:]=[0,2,0,2]
        powers=np.r_[np.arange(K),np.arange(K),[0]*4]
        f=c[:,None]*z**powers[:,None]
        out=f-1
        y=np.sum(out[:,:-2]*(kernel@out[:,:-2]),axis=0)
        low=np.sum(f*(F@f),axis=0)/N
        H=cn@((Hbase@f)**2)
        A=low-H
        a1,a=rms(A[:-2])
        y1,y2=rms(y)
        d1,d=rms(A[:-2]+y)
        E=B[0]@f[:,-1]**2/N
        B0=H[-2]
        F0=low[-2]
        assert B0>0 and F0>0
        scale=(B0/(3*E)**(1-h))**(1/h)
        split=((a+y2)/scale)**h
        fixed=E**(1-h)*y2**h/F0
        yield dict(n=n,W=N,Q=Q,model=model,A=a,Y=y2,L3A=L**3*a,L3Y=L**3*y2,
            B=B0,F0=F0,E=E,Acost=a/scale,Ycost=y2/scale,J=(d/scale)**h,
            split=split,strong=L**4*(a+y2),direct=fixed,
            change=max(abs(a1/a-1),abs(y1/y2-1),abs(d1/d-1)),solve=err)

def main():
    start=time.monotonic()
    with open('scores.csv','w',newline='',encoding='utf-8') as file:
        writer=None
        for group in [[10**a+2*j for j in range(16,32)] for a in [6,7,8]]+[[2**k] for k in range(16,29)]:
            def w(n):return int(n/(2*math.log(n)))
            lo=min(n//2-w(n) for n in group)
            hi=max(n//2+w(n) for n in group)
            J,X=factors(lo,hi)
            for n in group:
                sl=slice(n//2-w(n)-lo,n//2+w(n)-lo+1)
                for row in run(n,J[sl],X[sl]):
                    if writer is None:
                        writer=csv.DictWriter(file,fieldnames=list(row))
                        writer.writeheader()
                    writer.writerow(row)
                    if row['model']=='true':
                        print(n,*['%.7g'%row[t] for t in ['L3A','L3Y','split','direct']],round(time.monotonic()-start,2),flush=True)
                file.flush()
if __name__=='__main__':
    main()
