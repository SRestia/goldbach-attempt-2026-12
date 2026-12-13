"""Independent full sieves and integral of squared piecewise impulse response."""
import os
for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
import csv,math

def color(p,seed):
    mask=2**64-1
    x=(int(p)+seed*0x9e3779b97f4a7c15)&mask
    for sh,mul in [(30,0xbf58476d1ce4e5b9),(27,0x94d049bb133111eb)]:
        x=((x^(x>>sh))*mul)&mask
    return 1-2*((x^(x>>31))&1)

def norm(v,y):
    h=g=sq=0.
    last=0.
    for t,b in zip(v[::-1],y[::-1]):
        dt=t-last
        # exact integral over [0,dt] of e^(-2x)(g+x h)^2
        old=(g*g+(g+.5*h)*h)/2
        a=math.exp(-dt)
        g,h=a*(g+dt*h),a*h
        sq+=old-(g*g+(g+.5*h)*h)/2
        h+=b
        last=t
    sq+=(g*g+(g+.5*h)*h)/2
    return math.sqrt(2*math.pi*sq)

def check(row):
    n=int(row['N'])
    L=math.log(n)
    S=float(row['S'])
    z,z0=int(row['z']),int(row['z0'])
    prime=np.ones(n,bool)
    prime[:2]=False
    for p in range(2,math.isqrt(n)+1):
        if prime[p]: prime[p*p::p]=False
    ps=np.flatnonzero(prime)
    lam=np.zeros(n)
    mu=np.ones(n,np.int8)
    li=mu.copy()
    sig=[mu.copy(),mu.copy()]
    rough=[np.ones(n,bool),np.ones(n,bool)]
    for p in ps:
        if p<=z: rough[0][p::p]=False
        if p<=z0: rough[1][p::p]=False
        mu[p::p]*=-1
        if p*p<n: mu[p*p::p*p]=0
        t=int(p)
        while t<n:
            lam[t]=math.log(p)
            li[t::t]*=-1
            t*=int(p)
        if p>n//2 and prime[n-p]: u=-color(n-p,n)
        else: u=color(p,n)
        sig[0][p::p]*=u
        sig[1][p::p]*=color(p,n+1)
    V=np.prod(1-1./ps[ps<=z0])
    m=np.arange(1,n//2)
    r=n-m
    eligible=rough[0][r] & (mu[r]!=0)
    m=m[eligible]
    r=n-m
    w=prime[m]*np.log(m)
    v=np.log(n/m)
    weights=dict(true=mu[r]*w,Li=w,rawLi=mu[r]*(1+li[m]),
                 HA2=rough[1][m]*(mu[r]+rough[1][r])/V)
    for name,c in zip(('U','iid'),sig):
        weights[name]=w*(1+c[m])*(1-(1+c[r])*(1-mu[r]))
    diff=[]
    for key,a in weights.items():
        y=.5*a*v*np.exp(v/4)
        diff.append(norm(v,y)*L/S/n-float(row['Q_'+key]))
        diff.append(a.sum()*L/S/n-float(row['B0_'+key]))
    unit=np.gcd(np.arange(n),n)==1
    A=np.zeros(n)
    A[m]=mu[r]/2
    mc=np.flatnonzero((lam>0)&unit)
    vc=np.log(n/mc)
    yc=(A[mc]-A[unit].mean())*lam[mc]*vc*np.exp(vc/4)
    diff.append(norm(vc,yc)*L/S/n-float(row['Qproj']))
    diff.append(-yc.sum()/n-float(row['minus_proj']))
    print(n,'max absolute difference',max(map(abs,diff)))
    assert max(map(abs,diff))<1e-9

with open('samples.csv',newline='') as f:
    for row in csv.DictReader(f):
        if int(row['N']) in (1048576,2042040): check(row)
