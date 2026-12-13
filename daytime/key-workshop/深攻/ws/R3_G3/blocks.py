from scan import *
from math import isqrt

@njit
def row(n,r,z,sp,mu,v,div,sgn):
    v[:]=0.
    if r<=n//2 or r>=n or not mu[r] or not rough(r,z,sp):return
    v[0]=.5*mu[r]
    if not sp[r]:return
    k=1
    div[0]=1;sgn[0]=mu[r]
    w=r
    while w>1:
        p=int(sp[w]) or w
        w//=p
        if p*p>r:break
        for i in range(k):
            d=div[i]*p
            if d*d>=r:continue
            div[k]=d;sgn[k]=-sgn[i]
            a=.5-log(d)/log(r)
            if a>.01:
                if a<.02:
                    t=(a-.01)/.01
                    a*=exp(-1/t)/(exp(-1/t)+exp(-1/(1-t)))
                j=0
                while d>1:
                    d//=2;j+=1
                v[j]+=a*sgn[k]
            k+=1

@njit
def blocks(n,f,phi,S,sp,mu):
    L=log(n); z=exp(.35*L**.8)
    J=16
    avg=np.zeros(J);v=np.zeros(J);c=np.zeros(J);raw=np.zeros(J)
    div=np.zeros(1024,np.int64);sgn=np.zeros(1024,np.int64)
    for r in range((n//2+1)|1,n,2):
        if not mu[r] or not rough(r,z,sp) or not unit(r,f):continue
        row(n,r,z,sp,mu,v,div,sgn)
        avg+=v
    avg/=phi
    st=np.zeros((J,5));ar=np.zeros((J,5))
    for m in range(2,n):
        p=powerbase(m,sp)
        if not p:continue
        row(n,n-m,z,sp,mu,v,div,sgn)
        b=-log(p)*log(n/m)*(n/m)**.25/n
        if m==p and m<n//2:
            for j in range(J):
                raw[j]+=log(p)*v[j]
                update(ar,j,m,b*v[j])
        if n%p:
            for j in range(J):update(st,j,m,b*(v[j]-avg[j]))
        else:
            for l,h in f:
                if l!=p:continue
                d=n//h
                if d==1:break
                c[:]=0.
                for r in range((-m)%d,n,d):
                    if unit(r,f):
                        row(n,r,z,sp,mu,v,div,sgn)
                        c+=v
                for j in range(J):update(st,j,m,b*(c[j]/(h-h//l)-avg[j]))
    row(n,n-1,z,sp,mu,v,div,sgn)
    low=np.zeros(J)
    for j in range(J):
        x,y,d,old,s=st[j]
        if old:
            y=(2/old)*(y+x*log(old/2));x*=2/old
        cut=sqrt(max(0.,pi/2*(d-x*x-2*x*y-2*y*y)))
        ce=v[j]/2-avg[j]; co=v[j]/2
        arch=sqrt(pi/2)*L*n**(-.75)*(4/3)*(abs(ce)*4*2**(-.25)+abs(co)*.8*2**(-1.25))
        low[j]=max(0.,cut-arch)
    return np.vstack((norms(ar),norms(st),low,2*raw/n))*L/S

def check():
    # Direct trial division and dense kernel, including primitive lifts.
    def factors0(r):
        return [p for p in primes if r%p==0]
    for n in [512,630,1094,1680,2018]:
        primes=[m for m in range(2,n) if all(m%k for k in range(2,isqrt(m)+1))]
        z=exp(.35*log(n)**.8)
        a=np.zeros((n,16));u=np.array([gcd(r,n)==1 for r in range(n)])
        for r in range(n//2+1,n):
            ps=factors0(r)
            if min(ps)<=z or any(r%(p*p)==0 for p in ps):continue
            for d in range(1,isqrt(r)+1):
                if r%d:continue
                t=.5-log(d)/log(r)
                if t<=.01:continue
                if t<.02:
                    b=100*t-1
                    t*=exp(-1/b)/(exp(-1/b)+exp(-1/(1-b)))
                a[r,d.bit_length()-1]+=(-1)**len(factors0(r//d))*t
        mean=a[u].mean(axis=0)
        P=[];B=[];C=[]
        for p in primes:
            d=n
            while d%p==0:d//=p
            m=p
            while m<n:
                P.append(log(n/m))
                b=-log(p)*P[-1]*(n/m)**.25/n
                B.append(b*a[n-m]*(m==p))
                C.append(b*(a[u & ((np.arange(n)+m)%d==0)].mean(axis=0)-mean))
                m*=p
        t=np.abs(np.subtract.outer(P,P))
        K=pi/2*(1+t)*np.exp(-t)
        f=factors(n);S,phi=constants(n,f)
        sp,mu=sieve(n)
        b=blocks(n,f,phi,S,sp,mu)
        for j,w in enumerate([B,C]):
            direct=np.sqrt(np.maximum(0.,np.diag(np.array(w).T@K@np.array(w))))*log(n)/S
            assert np.max(abs(b[j]-direct))<1e-9
        print('checked',n,flush=True)

if __name__=='__main__':
    check()
    with open('scan.csv') as inp: data=list(csv.DictReader(inp))
    sp,mu=sieve(max(int(a['N']) for a in data))
    with open('blocks.csv','w',newline='') as out:
        wr=csv.writer(out)
        wr.writerow('group N prime_sum primitive_sum lower_sum D_M prime0 primitive0 lower0'.split())
        for a in data:
            n=int(a['N']);f=factors(n);S,phi=constants(n,f)
            b=blocks(n,f,phi,S,sp,mu)
            for j,key in enumerate(['prime','primitive','lower','B0_M']):
                assert abs(b[j,0]-float(a[key]))<1e-9
            wr.writerow([a['group'],n,*abs(b).sum(axis=1),*b[:3,0]])
            if n%100==0:out.flush()
