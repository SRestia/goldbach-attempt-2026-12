"""Small reference calculation, using sympy factorization and direct (a,b)."""
import sympy as sp
from core import *
from functools import lru_cache
@lru_cache(None)
def fac(x):
    return sp.factorint(x)
def mu(x):
    return int(sp.mobius(x))
def pp(x):
    if x>1 and len(fac(x))==1:return math.log(next(iter(fac(x))))
    return 0.
def step(x):
    if x<=.001:return 0.
    if x>=.999:return 1.
    return 1/(1+math.exp(1/x-1/(1-x)))
def ref(n):
    y,z,norm,M=params(n)
    L=math.log(n)
    h=1/32
    def R(x,Y):
        return min(fac(x),default=math.inf)>Y
    def HA(x):
        return norm*R(x,y)*(1+mu(n-x)*R(n-x,y))
    def col(p):
        if 2*p==n:return -1
        if 2*p>n and sp.isprime(n-p):return -coin(n-p,101)
        return coin(p,101)
    G={}
    for m in range(1,n//2):
        r=n-m
        if not R(r,z) or not mu(r):continue
        def f(d):
            a=.5-math.log(d)/math.log(r)
            return a*step(a/h-1)
        H=sum(mu(d)*f(d) for d in sp.divisors(r))
        ch=math.prod(col(p) for p in fac(r))
        G[m]=(H*mu(r),H,H*(1-(1+ch)*(1-mu(r))))
    vals=np.zeros(13)
    for a in range(2,n//4+1):
        D=sp.divisors(a)
        c=sum(mu(d) for d in D if d>16)
        cs=-sum(mu(d)*step(2-10*math.log(d)/L) for d in D)
        for b in range(2,(n//2-1)//a+1):
            if a*b not in G:continue
            F,H,Fn=G[a*b]
            lam=pp(b)
            colb=col(b) if sp.isprime(b) else 0
            vals+=np.array([-lam*F,lam*abs(F),-lam*coin(n-a*b,20261212)*H,
                            -lam*(1+colb)*Fn,-lam*H,-HA(b)*F,-lam*(1+colb)*F,
                            -lam*(1+(-1)**sum(fac(b).values()))*F,
                            lam*F*c*(b>16),lam*F*cs*(b>n**.29),abs(lam*F*cs)*(b>n**.29),
                            -lam*F*(b<=n**.48),-lam*F*(a>=n**.52)])
    s=sieve(n)
    v,b=run(n,s,y,z,norm,h,16)
    w,*_=scan(n,s,z,h)
    actual=np.r_[v[[0,1,2,4,5,6,7,8]],b[:,2].sum(),w[[11,12,3,7]]]
    print(n,'max unscaled difference', np.max(abs(vals-actual)),flush=True)
    assert np.allclose(vals,actual,atol=1e-7,rtol=1e-10)
for n in [10000,32768,60060,99998]:ref(n)
