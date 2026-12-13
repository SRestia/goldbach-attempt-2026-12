import os
for name in ('OMP','OPENBLAS','MKL','NUMBA','NUMEXPR'):
    os.environ[name+'_NUM_THREADS']='1'
import numpy as np, csv, math
from numba import njit
from math import log,ceil,comb
from numpy.polynomial.polynomial import polyval

@njit
def sieve(n):
    # odds only, indexed by m//2. Least prime factor, multiplicity and square flag.
    p=np.zeros(n//2,np.int32)
    o=np.zeros(n//2,np.int8)
    sf=np.ones(n//2,np.bool_)
    for i in range(1,len(p)):
        if p[i]==0:
            q=2*i+1
            p[i]=q
            if q*q<n:
                for j in range(q*q//2,len(p),q):
                    if p[j]==0: p[j]=q
            o[i]=1
        else:
            q=p[i]
            r=(2*i+1)//q
            o[i]=1+o[r//2]
            sf[i]=sf[r//2] and p[r//2]!=q
    return p,o,sf

@njit
def hist(n,p,o,sf,cut,Q):
    np.random.seed(n)
    good=np.ones(n//2,np.bool_)
    d=n
    while d%2==0: d//=2
    while d>1:
        q=p[d//2]
        for j in range(q//2,len(good),q): good[j]=False
        while d%q==0: d//=q
    tab=np.zeros((20,20),np.int64)
    old=np.zeros_like(tab)
    half=np.zeros((2,40,3),np.int64)
    groups=np.zeros((cut+1,cut+1),np.int64)
    for i in range(1,n//4+1):
        j=n//2-1-i
        if j<=i or not good[i]: continue
        x=o[i]-1
        y=o[j]-1
        tab[x,y]+=1
        tab[y,x]+=1
        if x==0 or y==0:
            a=2*np.random.randint(2)-1 if x==0 else 0
            b=2*np.random.randint(2)-1 if y==0 else 0
            for h in range(2):
                if h and x+y==0: b=-a
                half[h,x+y,0]+=2
                half[h,x+y,1]+=2*(a+b)
                half[h,x+y,2]+=2*a*b
        if sf[i] and sf[j]:
            if p[i]>13 and p[j]>13:
                old[x,y]+=1
                old[y,x]+=1
            if x==y==1 and p[i]<=cut and p[j]<=cut:
                if (2*i+1)//p[i]>Q and (2*j+1)//p[j]>Q:
                    groups[p[i],p[j]]+=1
    return tab,old,half,int((groups//2*2).sum())

def translate(h,c,b):
    return np.array([b**i*sum(comb(j,i)*c**(j-i)*h[j] for j in range(i,len(h))) for i in range(len(h))])

def evaluator(n,h):
    M=int(h.sum())
    A=h.sum(axis=1)/M
    rho=A[0]
    J=ceil(log(35000*(1+log(n))**6)/log(4/3))
    K=np.array([1.])
    for d in range(3,98,2):
        if n%d and all(d%k for k in range(2,math.isqrt(d)+1)):
            K=np.convolve(K,np.array([1.,0.,0.])-np.array([1.,-2.,1.])/(d-1)**2)
    kap=K[0]
    # Only the double-composite histogram and the true marginal are needed.
    cc=h.copy()
    cc[0,:]=cc[:,0]=0
    def diagonal(t):
        return np.bincount(np.indices(t.shape).sum(axis=0).ravel(),t.ravel(),minlength=40)/M
    Z=diagonal(cc)
    Z[:len(A)]+=2*(A-cc.sum(axis=1)/M)
    Z[0]+=cc.sum()/M-1
    assert max(abs(Z-diagonal(h)))<1.e-14
    exp=np.r_[1.,np.cumprod(log(rho)/np.arange(1,J+1))]/rho
    R=np.array([[comb(j,i)*(-.75)**(j-i)*.25**i if j>=i else 0. for j in range(1,J+1,2)] for i in range(J+1)])
    def vec(poly):
        d=np.convolve(exp,translate(poly,.5,.5))
        return 2*(R@d[1:J+1:2])/kap
    base=vec(Z)-vec(np.convolve(np.convolve(A,A),K))
    w=.125*(1.+np.exp(2j*np.pi*np.arange(512)/512))
    def ref(z):
        return rho**(2*(z-1))*(polyval(z,Z)-polyval(z,A)**2*polyval(z,K))
    b=ref(w)-ref(1-w)
    checks=[]
    def score(delta):
        v=base+vec(delta/M)
        def change(z): return rho**(2*(z-1))*polyval(z,delta/M)
        fft=np.fft.fft(b+change(w)-change(1-w))/512/kap
        checks.append(max(max(abs(fft[:J+1]-v)),abs(np.linalg.norm(fft,1)-abs(v).sum()),
                          abs(polyval(-1.,v)-(1+(Z.sum()-1+delta.sum()/M)/kap-(h[0,0]+delta[0])/(M*kap*rho**2))*(-1))))
        assert checks[-1]<2.e-10,checks[-1]
        return abs(v).sum()
    return score,checks,dict(N=n,M=M,P00=h[0,0],rho=rho,kappa=kap,J=J)

def smooth(primes,n):
    nums=[1]
    for q in primes:
        before=nums[:]
        d=q
        while d<n:
            nums.extend(i*d for i in before if i*d<n)
            d*=q
    return sorted(nums)

def experiment(n,p,o,sf):
    L=log(n)
    width=int(n/(2*L))
    Q=math.floor(n**(1/3)+1.e-8)
    cut=int(n**.25)
    h,old,half,count=hist(n,p,o,sf,cut,Q)
    phi=d=n
    for q in range(2,math.isqrt(n)+1):
        if d%q==0:
            phi-=phi//q
            while d%q==0:d//=q
    if d>1: phi-=phi//d
    assert h.sum()==phi-2
    score,checks,row=evaluator(n,h)
    rng=np.random.default_rng(n)
    def blank():return np.zeros(40)
    row['true']=score(blank())
    row['OM_empty']=row['true']
    for name,t in [('OM_switch',h),('OM_rough',old)]:
        v=np.zeros(20)
        v[1:4]=[1,-2,1]
        mat=np.outer(v,v)
        sel=mat!=0
        amp=.5*min(t[sel]/abs(mat[sel]))
        assert not np.any(mat.sum(0)) and not np.any(mat@np.arange(len(v)))
        row[name+'_amp']=amp
        row[name]=max(score(s*amp*np.convolve(v,v)) for s in (-1,1))
    def add(d,k,a,b):
        d[k:k+3]+=np.array([a+b+a*b,-a-b-2*a*b,a*b])
    def evaluate_points(weights,nu=False):
        if nu:
            weights={m:v for m,v in weights.items() if sf[m//2] and o[m//2]%2==1}
        d=blank()
        for m in weights:
            r=n-m
            if math.gcd(m,n)!=1 or not (2<=m<=n-2) or (r in weights and r<m): continue
            add(d,int(o[m//2]+o[r//2]-2),weights[m],weights.get(r,0.))
        return score(2*d)
    def prime(m):return m>=3 and m%2==1 and o[m//2]==1
    def stars(name,ks,primes,lo,hi,lo2,hi2):
        edges=[]
        for k in ks:
            for q in range(int(lo2/k),int(hi2/k)+1):
                m=n-k*q
                if lo2<k*q<hi2 and lo<m<hi and prime(q) and prime(m):
                    assert math.gcd(m,n)==1 and q>max(primes)
                    edges.append((m,q))
        assert len(set(m for m,q in edges))==len(edges)
        row[name+'_B']=len(edges)
        sig={q:float(rng.choice([-1,1]))/2 for q in sorted(set(q for m,q in edges))}
        nums=smooth(primes,n)
        for s in (1,-1):
            weights={m:1. for m in nums if m!=1 and m not in primes}
            vertices={**sig,**{m:s*sig[q] for m,q in edges}}
            for m,val in vertices.items():
                for i in nums:
                    if i*m>=n: break
                    assert i*m not in weights
                    weights[i*m]=val
            label=name+('p' if s>0 else 'm')
            row[label]=evaluate_points(weights)
            row[label+'_nu']=evaluate_points(weights,True)
    E=[]
    for m in range(n//2-width,n//2+width+1):
        if m%3==0 and (n-m)%5==0 and prime(m//3) and prime((n-m)//5):
            assert math.gcd(m,n)==1
            E.append((m//3,(n-m)//5))
    E=E[:len(E)//2*2]
    sig=rng.permutation(np.tile([-.5,.5],len(E)//2))
    row['RW_B']=len(E)
    row['wide_B']=count
    for s,letter in [(1,'p'),(-1,'m')]:
        for name,num in [('RW',len(E)),('wide',count)]:
            d=blank()
            d[2:5]=s*num*.5*np.array([1.,-2.,1.])
            row[name+letter]=score(d)
            d[3:5]=0.
            row[name+letter+'_raw']=score(d)
        w={m*i:b for (m,q),b in zip(E,sig) for i in range(1,n//m+1,2) if m*i<n}
        w.update({q*i:s*b for (m,q),b in zip(E,sig) for i in range(1,n//q+1,2) if q*i<n})
        row['RWmult'+letter]=evaluate_points(w)
    x=n/2/(1+.05/log(n/2))
    end=x+x/(10*log(x))
    stars('PW',[15],[3,5],x,end,x,end)
    x=n/1.1
    stars('DY',[15,21,33],[3,5,7,11,13,17,19,23,29,31],.40*x,.45*x,.65*x,.70*x)
    for name,v in zip(('iid','U'),half):
        d=blank()
        for k,(_,a,b) in enumerate(v[:-2]):
            d[k:k+3]+=[a+b,-a-2*b,b]
        row[name]=score(d)
    for name in ('Selberg','reflection','V'):
        d=blank()
        for i,j in zip(*np.nonzero(h)):
            a,b=2*(i%2)-1,2*(j%2)-1
            if name=='reflection': a=b=-a*b
            if name=='V': a=b=-int(i+j==0)
            tmp=blank()
            add(tmp,i+j,a,b)
            d+=tmp*h[i,j]
        row[name]=score(d)
    row['check']=max(checks)
    return row

if __name__=='__main__':
    ns=[1000000,1021020,2**20,2**22,9699690,10000016,2**24,38798760,2**26,96996900,99860618,100000000]
    p,o,sf=sieve(max(ns))
    with open('oms.csv','w',encoding='utf8',newline='') as f:
        for n in ns:
            r=experiment(n,p,o,sf)
            if n==ns[0]:
                writer=csv.DictWriter(f,fieldnames=list(r))
                writer.writeheader()
            writer.writerow(r)
            f.flush()
            print(n,r['true'],r['RW_B'],r['PW_B'],r['DY_B'],r['wide_B'],r['check'],flush=True)
