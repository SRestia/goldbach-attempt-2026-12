"""Independent checks for CSALV. Run with -I -B. No external data."""
import os
for name in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
import math
import numpy as np
import csv
M=5000000
i=np.arange(M+1,dtype=np.int32)
spf=i.copy()
for p in range(2,math.isqrt(M)+1):
    if spf[p]==p:
        np.minimum(spf[p*p::p],p,out=spf[p*p::p])
pr=(i>=2)&(i==spf)
ps=i[pr]
mu=np.zeros(M+1,dtype=np.int8)
om=mu.copy()
mu[1]=1
rng=np.random.default_rng(1127)
chi=rng.choice(np.array([-1,1],np.int8),size=M+1)
chi[1]=1
for j in range(1,M.bit_length()):
    x=i[2**j:2**(j+1)]
    y=x//spf[x]
    mu[x]=-mu[y]*(spf[x]!=spf[y])
    om[x]=1+om[y]
    chi[x]=chi[y]*chi[spf[x]]
w=np.log(i.clip(min=1))*pr
def rough(x,z):
    return (x==1)|(spf[x]>z)
def V(z):
    return np.prod(1.-1./ps[ps<=z])
def calc(a,n):
    t=.5/np.log(np.log(n))
    k=np.arange(len(a)) if np.ndim(n)==0 else np.arange(len(a))[:,None]
    u=t**(k-2)*a
    return np.array([np.sum(u*q,axis=0) for q in [(3-k+(-1.)**k)/2,
        (3.5-k+.5*(-1.)**k)/2,(5.**(3-k)-1)/4]])
def white():
    T=2**20
    n=i[100:T+1:2]
    o=om[:T+1]*(mu[:T+1]!=0)
    H=[None]+[np.fft.rfft(o==k,2*T) for k in range(1,int(o.max())+1)]
    a=np.zeros((2*len(H)-1,len(n)))
    err=0
    for k in range(2,len(a)):
        h=sum(H[j]*H[k-j] for j in range(1,len(H)) if 1<=k-j<len(H))
        y=np.fft.irfft(h)[n]
        err=max(err,np.abs(y-y.round()).max())
        a[k]=y.round()
    assert err<1.e-5 and a[2].min()>0
    print('NW order Q Q* diff. FFT error',err,'count',len(n))
    vals=calc(a,n)/a[2]
    targets=set([10**6,T])
    for lo,hi in [(100,5000),(100,T),(100000,T),(500000,T)]:
        b=np.where((n>=lo)&(n<=hi))[0]
        arg=b[np.argmin(vals[:,b],axis=1)]
        targets.update(n[arg].tolist())
        print(lo,hi,'worst N',n[arg],'min',vals[np.arange(3),arg],'nonpositive',(vals[:,b]<=0).sum(1))
    for N in sorted(targets):
        m=i[2:N-1]
        r=N-m
        ok=mu[m]*mu[r]!=0
        m,r=m[ok],r[ok]
        k=om[m]+om[r]
        A=np.bincount(k,minlength=len(a))
        assert np.array_equal(A,a[:,(N-100)//2])
        print('direct',N,A[2:].tolist(),calc(A,N)/A[2])
        if N not in [10**6,T,int(n[vals[1].argmin()])]: continue
        rng1=np.random.default_rng(N)
        bit=rng1.integers(0,2,N)
        U=bit.copy()
        U[r[(m<r)&pr[m]&pr[r]]]=1-bit[m[(m<r)&pr[m]&pr[r]]]
        U[N//2]=0
        for label,b in [('U',np.where(pr[:N],2*U,1)),('half',np.where(pr[:N],2*bit,1)),
                        ('Selberg',1+(-1)**om[:N]),('V',1-(pr[:N]&pr[N:0:-1]))]:
            B=np.bincount(k,b[m]*b[r],minlength=len(a))
            print(N,label,'G/Gtrue, lower/Gtrue',B[2]/A[2],calc(B,N)/A[2])
        mask=(k==5)&(om[m]>=2)&(om[r]>=2)
        print(N,'k5(2,3)',mask.sum(),'critical product',1+calc(A,N)[1]/(mask.sum()*(.5/math.log(math.log(N)))**3))
        b=np.ones(N)
        ix=m[mask&(m<r)]
        b[ix]=b[N-ix]=128*(rng1.random(len(ix))<1/128)
        B=np.bincount(k,b[m]*b[r],minlength=len(a))
        print(N,'pair-preserving spike',B[2]/A[2],calc(B,N)/A[2])
def stat(X):
    full=np.sum((X@X.T)**2)
    diag=np.sum((X**2).sum(0)**2)+np.sum((X**2).sum(1)**2)-np.sum(X**4)
    return np.array([full,full-diag])
def box(n,A,C,z,w0,extra=False):
    a=i[A:2*A]
    c=i[C:2*C]
    a=a[(spf[a]>z)&(mu[a]!=0)]
    c=c[(spf[c]>z)&(mu[c]!=0)]
    r=a[:,None]*c
    r=np.where((n//2<r)&(r<n),r,0)
    ok=mu[r]!=0
    m=n-r
    W=w[m]*ok
    R=rough(m,w0)*ok
    c0=W.sum()/R.sum()
    S=R*c0
    base=stat(W)
    def ratios(K):
        s=stat(K)
        return [s[0]/base[0],s[1]/base[1],s[0]**.25*math.sqrt(W.size)/W.sum()]
    z0=int(math.exp(math.sqrt(math.log(n))))
    b=rough(m,z0)*ok/V(z0)
    if extra:
        print('box N A C z w0 #a #c valid primes fit theory',n,A,C,z,w0,len(a),len(c),ok.sum(),(W>0).sum(),c0,1/V(w0))
        rng2=np.random.default_rng(n)
        _,inv=np.unique(m,return_inverse=True)
        bit=rng2.integers(0,2,m.size)[inv.reshape(m.shape)]
        assert np.all(chi[r[ok]]==(chi[a,None]*chi[None,c])[ok])
        for tag,K in [('true',W-S),('theory',W-R/V(w0)),('reflect',W*(1+mu[r])-S),
                      ('HA2-b',b*mu[r]*rough(r,z0)),('U/half',W*2*bit-S),
                      ('V',W*(~pr[r])-S),('mult+',W*(1+chi[r])-S),('mult-',W*(1-chi[r])-S)]:
            print(tag,'full off norm',np.array(ratios(K)))
    return [n,A,C,z,w0,*ratios(W-S),*ratios(W-R/V(w0)),max(ratios(W*(1+t*chi[r])-S)[2] for t in [1,-1])]
def boxes():
    for n,A,C,z in [(2000000,600,1200,19),(5000000,1000,2000,23)]:
        box(n,A,C,z,z,True)
    rows=[]
    for n in range(2000000,5000001,2000):
        A=int(math.sqrt(.19*n))
        L=math.log(n)
        z=int(math.exp(.35*L**.8))
        for w0 in [z,int(L*L)]:
            rows.append(box(n,A,2*A,z,w0))
    with open('boxes.csv','w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow('N A C z w0 fit_full fit_off fit_norm theory_full theory_off theory_norm shadow_norm'.split())
        writer.writerows(rows)
    for j in [0,1]:
        data=rows[j::2]
        for k in [5,6,7,8,10]:
            worst=max(data,key=lambda row:abs(row[k]))
            print('max abs col',k,worst[:5],np.array(worst[5:]))
        print('min/max',np.min(data,0)[5:],np.max(data,0)[5:])
        box(*max(data,key=lambda row:row[5])[:5],True)
if __name__=='__main__':
    white()
    boxes()
