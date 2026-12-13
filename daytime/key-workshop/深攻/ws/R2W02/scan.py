"""W02 fixed-window screening and recomputation in the moving windows. Python -B."""
import os
for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
import math, csv, time, sys
import numpy as np
from scipy.fft import rfft,irfft,next_fast_len
from numpy.polynomial.polynomial import polyval
from functools import lru_cache
r=1/8
x=(1-r)/math.sqrt(r)
h=2*math.atan(x/2)/math.pi
def nodes(size):
    # theta=theta_max*(1-u^2) removes the square-root singularity
    u=(np.arange(size)+.5)/size
    y=x/np.tan((math.pi*h/2)*(1-u*u))
    s=(2/(y+np.sqrt(y*y-4)))**2
    return (s+r)/2/(1+r*s),2*u/size
z,w=nodes(1024)
def rms(coef):
    return math.sqrt(w@(polyval(z,coef)**2))
def sieve(limit):
    prime=np.ones(limit+1,bool)
    prime[:2]=False
    for p in range(2,math.isqrt(limit)+1):
        if prime[p]: prime[p*p::p]=False
    om=np.zeros(limit+1,np.int8)
    # omega(ip)=1+omega(i); count directly using prime powers
    for p in np.flatnonzero(prime[:limit//2+1]).tolist():
        d=p
        while d<=limit:
            om[d::d]+=1
            d*=p
    om[prime]=1
    return om-1
def window(n):
    rad=int(n/(2*math.log(n)))
    lo=n//2-rad
    v=omega[lo:lo+2*rad+1]
    assert len(v)==2*rad+1
    Q=round(len(v)**(1/3))
    if Q**3>len(v): Q-=1
    return lo,v,Q
@lru_cache(None)
def tables(Q):
    d=np.arange(1,Q+1)
    mu,phi=np.ones(Q+1,int),np.arange(Q+1)
    for p in range(2,Q+1):
        if phi[p]==p:
            phi[p::p]-=phi[p::p]//p
            mu[p::p]*=-1
            mu[p*p::p*p]=0
    D,E=d[:,None],d[None,:]
    g=np.gcd(D,E)
    period=D*E//g
    inv=np.array([[pow(a//math.gcd(a,b),-1,b//math.gcd(a,b)) for b in range(1,Q+1)] for a in range(1,Q+1)])
    R=np.where(D%E==0,mu[D//E]*E,0)
    return d,phi[1:],g,period,inv,R
def histogram(v,lo,Q,K):
    return np.array([np.bincount(v[(-lo)%d::d],minlength=K) for d in range(1,Q+1)],float)
def grams(n,lo,N,Q):
    d,phi,g,per,inv,R=tables(Q)
    direct=(N+per-1-((-lo)%per))//per
    crt=(n//g)*inv*d[:,None]
    cross=np.where(n%g==0,(N+per-1-((crt-lo)%per))//per,0)
    assert np.array_equal(cross,cross.T)
    c=R@(n%d==0)
    bases=[]
    # Ramanujan basis removes the null space exactly before solving
    for t in (1,-1):
        keep=phi+t*c>0
        U=R[keep]/np.sqrt(phi[keep,None])
        G=U@((direct+t*cross)*.5/N)@U.T
        V=np.linalg.solve(np.linalg.cholesky(G),U)
        bases.append(V)
    return c,R/phi[:,None],bases
def sq(A,c):
    G=(A.T*c)@A
    i=np.arange(len(A.T))
    return np.bincount((i[:,None]+i).ravel(),G.ravel())
def measure(n,mode='real'):
    L=math.log(n)
    lo,v,Q=window(n)
    N=len(v)
    K=int(v.max())+1
    B=histogram(v,lo,Q,K)
    C=histogram(v[::-1],lo,Q,K)
    ij=v+v[::-1]
    T=np.bincount(ij,minlength=2*K-1)/N
    count=round(T[0]*N)
    M=3*polyval(.25,B[0])/N
    edges=0
    if mode!='real':
        rng=np.random.default_rng(n)
        a=np.ones(N)
        if mode in ['half','U']:
            pr=np.flatnonzero(v==0)
            a[pr]=2*rng.integers(2,size=len(pr))
            if mode=='U':
                left=np.flatnonzero(ij[:N//2]==0)
                a[N-1-left]=2-a[left]
                if v[N//2]==0:a[N//2]=0
        elif mode in ('plus','minus','iid'):
            i=np.arange((-lo)%3,N,3)
            i=i[((n-lo-i)%5==0)&(omega[(lo+i)//3]==0)&(omega[(n-lo-i)//5]==0)]
            i=i[:len(i)//2*2]
            edges=len(i)
            assert np.all(v[i]==1) and np.all(v[N-1-i]==1)
            signs=rng.permutation(np.tile([-1.,1.],edges//2))
            a[i]+=.5*signs
            a[N-1-i]+=.5*({'plus':signs,'minus':-signs,'iid':rng.permutation(signs)}[mode])
        else: raise ValueError(mode)
        ix=np.flatnonzero(a!=1)
        for d in range(1,Q+1):
            for mat,base in [(B,lo+ix),(C,n-lo-ix)]:
                I=ix[base%d==0]
                mat[d-1]+=np.bincount(v[I],a[I]-1,minlength=K)
        if mode in ('plus','minus','iid'):
            assert np.array_equal(B,histogram(v,lo,Q,K)) and np.array_equal(C,histogram(v[::-1],lo,Q,K))
        M=3*polyval(.25,np.bincount(v,a*a,minlength=K))/N
        old=T.copy()
        T=np.bincount(ij,a*a[::-1],minlength=2*K-1)/N
        if mode in ('plus','minus'):
            old[2]+=dict(plus=1,minus=-1)[mode]*edges/(2*N)
            assert np.max(np.abs(old-T))<1e-14
    c,R,bases=grams(n,lo,N,Q)
    H=sq(R@B/N,c)
    F=sq(bases[0]@(B+C)/2/N,1)-sq(bases[1]@(B-C)/2/N,1)
    Y,A,D=T-F,F-H,T-H
    y,b,d=map(rms,[Y,A,D])
    scale=M**(1-h)/H[0]
    return dict(n=n,mode=mode,N=N,Q=Q,pairs=count,weighted=round(N*T[0],4),expected=N*H[0],
                edges=edges,Ry=y*L**3,Ra=b*L**3,J=scale*d**h,split=scale*(y+b)**h,
                strong=L**4*(y+b),y0=Y[0]*L**3,y1=Y[1]*L**3,y2=Y[2]*L**3,
                yhalf=polyval(.5,Y)*L**3,ymin=polyval(.0625,Y)*L**3,M=M)
def proxy(mid):
    lo,v,Q=window(mid)
    N=len(v)
    d,phi,g,per,inv,R=tables(Q)
    a=R@histogram(v,lo,Q,int(v.max())+1)/phi[:,None]/N
    shift=np.arange(-(N//48),N//48+1)*2
    ns=mid+shift
    mask=(ns>=10**7)&(ns<=10**8)
    shift,ns=shift[mask],ns[mask]
    # exact convolution in a fixed window, scaled by overlap
    size=next_fast_len(2*N-1,real=True)
    def values(A):
        weights=R.T@(A*A)
        result=np.zeros(len(ns))
        for q,t in enumerate(weights,1):
            step=q//math.gcd(2,q)
            result[(-int(ns[0])//2)%step::step]+=t
        return result
    base=values(a[:,0])
    err=np.zeros(len(ns))
    for zz,ww in [(0.086,.61),(.19,.29),(.35,.1)]:
        arr=(zz**np.arange(a.shape[1]))[v]
        t=irfft(rfft(arr,size)**2,size)[N-1+shift]/(N-np.abs(shift))
        err+=ww*(t-values(polyval(zz,a.T)))**2
    picks=set()
    for score in (err,err**(h/2)/base):
        picks.update(ns[np.argsort(score)[-12:]].tolist())
    return picks,len(ns)
def save(filename,items):
    with open(filename,'w',newline='') as f:
        for j,(n,mode) in enumerate(items):
            row=measure(n,mode)
            if not j:
                writer=csv.DictWriter(f,fieldnames=row)
                writer.writeheader()
            writer.writerow(row)
            if j%100==0:
                f.flush()
                print(j,n,time.time()-start,flush=True)
if __name__=='__main__':
    start=time.time()
    omega=sieve(53000000)
    print('sieve',time.time()-start,flush=True)
    if sys.argv[1]=='main':
        sample={10**a+2*j for a in (6,7,8) for j in range(32)}
        sample.update(range(510510,10**8+1,510510))
        for center in (1000024,9699690,10210200,20420400,96996900):
            sample.update(center+2*j for j in range(-32,33))
        save('direct.csv',[(n,'real') for n in sorted(sample)])
    elif sys.argv[1]=='multiples':
        save('multiples.csv',[(n,'real') for n in range(30030*334,10**8+1,30030)])
    elif sys.argv[1]=='screen':
        sample=set()
        for mid in [10020000+50000*j for j in range(16)]+[12000000,15000000,20000000,30000000,51051000,80000000,96996900,99800000]:
            picks,num=proxy(mid)
            print(mid,num,len(picks),flush=True)
            sample.update(picks)
        save('screen.csv',[(n,'real') for n in sorted(sample)])
    else:
        z,w=nodes(16384)
        save('controls.csv',[(int(n),m) for n in sys.argv[2:] for m in ('real','plus','minus','iid','half','U')])
