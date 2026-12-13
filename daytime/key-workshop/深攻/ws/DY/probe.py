import math, csv, time, os
assert os.environ['OMP_NUM_THREADS']=='1'
import numpy as np
from numba import njit

@njit
def sieve(n):
    ps=np.empty(n//16+100000,np.int32)
    pr=np.zeros(n+1,np.int8)
    mu=np.zeros_like(pr); lam=np.zeros_like(pr); f=np.zeros_like(pr)
    mu[1]=lam[1]=f[1]=1
    m=0
    np.random.seed(37112)
    for i in range(2,n+1):
        if lam[i]==0:
            ps[m]=i; m+=1; pr[i]=1
            mu[i]=lam[i]=-1
            f[i]=1 if i==3 or np.random.random()<.5 else -1
        for j in range(m):
            p=ps[j]; t=i*p
            if t>n: break
            lam[t]=-lam[i]; f[t]=f[i]*f[p]
            if i%p==0: break
            mu[t]=-mu[i]
    return ps[:m],pr,mu,lam,f

@njit
def wheel(z,ps):
    u=1; val=1.
    for p in ps:
        if p>z: break
        u*=p; val*=p/(p-1.)
    w=np.full(u,val)
    for p in ps:
        if p>z: break
        w[::p]=0
    return w

@njit
def calc(n,ps,pr,mu,lam,f,rand,coins,sg):
    l=math.log(n); a=.499*l
    z=math.exp(math.log(l)**2/4)
    w=wheel(z,ps)
    # reset masked f, then change prime signs and all their multiples
    fake=f[:n+1]*np.abs(mu[:n+1])
    for k in (1,3):
        if n<=25: break
        lo=n//2 if k==1 else n//5
        hi=(n-1)//k
        for i in range(np.searchsorted(ps,lo+1),np.searchsorted(ps,hi+1)):
            q=ps[i]; p=n-k*q
            b=(pr[p]*math.log(p)-w[p%len(w)])/l
            sign=1 if coins[i]<(1+b)*.5 else -1
            for t in range(1,n//q+1):
                fake[q*t]=sign*f[t]*abs(mu[t])
    y=yr=yl=yf=pair=sy=su=si=ap=sf=fy=fb=sep=0.
    u0=ui=0.
    for p in ps:
        if p*2>=n: break
        r=n-p; v=math.log(p); b=mu[r]; g=pr[r]
        y+=v*b; yr+=v*rand[r]; yl+=v*lam[r]; yf+=v*fake[r]
        pair+=v*g; sf+=v*abs(b)
        # zero pairing: source kept at 2 or 0. complement multiplier 2 minus source on a pair
        c=2 if coins[len(ps)+p]<.5 else 0
        j=2 if coins[len(ps)+r]<.5 else 0
        su+=v*c*(b+g); si+=v*c*(b+(1-j)*g)
        ui+=v*c*g*j
        sep+=v*pr[r//3]*(r%3==0 and 5*(r//3)>n)
    for d in range(1,n):
        r=n-d
        if 2*d<n:
            v=w[d%len(w)]
            fy+=v*mu[r]; fb+=v*(mu[r]+pr[r])
    A=int(n**.502)+1; B=int(n**.499)+1
    zz=zr=zl=zf=0.
    for d in range(B,n//2+1):
        r=n-d
        if r<A: continue
        u=(a-math.log(d))*(a-math.log(r))*(1+(d>=A and d<r))
        zz+=u*(mu[d]*mu[r]); zr+=u*(rand[d]*rand[r])
        zl+=u*(lam[d]*lam[r]); zf+=u*(fake[d]*fake[r])
    h=l/sg/n; t=l*l/n
    return (n,sg,y*h,yr*h,yl*h,yf*h,zz*t,zr*t,zl*t,zf*t,pair*h,sep*h,sf*h,
            su*h,si*h,ui*h,fy*h,fb*h)

def factor(n):
    s=1.320323631693739; a=[];i=2
    while i*i<=n:
        if n%i==0:
            if i>2:s*=(i-1)/(i-2)
            k=0
            while n%i==0:n//=i;k+=1
            a.append(str(i)+('^'+str(k) if k>1 else ''))
        i+=1
    if n>1:
        if n>2:s*=(n-1)/(n-2)
        a.append(str(n))
    return s,'*'.join(a)

def run():
    start=time.time()
    rng=np.random.default_rng(20261212)
    samples=[]
    for x,k in [(10**4,256),(10**5,256),(10**6,192),(10**7,100),(10**8,48)]:
        samples+=sorted(rng.choice(9*x//2,k,replace=False)*2+x)
    special=[10**9, 2**29, 2**28, 2**26, 223092870, 9699690, 73513440, 998244352, 999999998, 999999996]
    header='N S Y Yr Yl Yf Z Zr Zl Zf P P3 sf UY IY IP WY WB factors group'.split()
    with open('samples.csv','w',newline='') as out:
        wr=csv.writer(out);wr.writerow(header)
        prev=0
        for stop in (10000,1000000,10000000,100000000,1000000000):
            ps,pr,mu,lam,f=sieve(stop)
            print('sieved',stop,len(ps),time.time()-start,flush=True)
            rr=np.random.default_rng(2099)
            rand=rr.integers(0,2,size=stop+1,dtype=np.int8)*2-1
            rand[mu==0]=0
            coins=np.random.default_rng(2016).random(len(ps)+stop+1,dtype=np.float32)
            for n in sorted(set(list(range(4,10000,2))+samples+special)):
                if n<=prev or n>stop:continue
                n=int(n)
                sg,fac=factor(n)
                row=calc(n,ps,pr,mu,lam,f,rand,coins,sg)
                wr.writerow([*row,fac,'all' if n<10000 else 'special' if n in special else 'random'])
                if n>10**7:out.flush();print(n,round(time.time()-start,1),flush=True)
            out.flush()
            del ps,pr,mu,lam,f,rand,coins
            prev=stop
    print('done',time.time()-start)
if __name__=='__main__':run()
