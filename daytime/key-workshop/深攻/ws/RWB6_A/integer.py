"""Fixed point certificates, with enclosure justification in 结果.md. Run using python -B."""
from math import gcd
from functools import lru_cache
import numpy as np
from audit import get
Q=10**36
def atanh2(a,b):
    z=Q*a//b
    s=0
    for i in range(52):
        s+=2*z//(2*i+1)
        z=z*a*a//(b*b)
    return s
log2=atanh2(1,3)
@lru_cache(None)
def ln(x):
    k=x.bit_length()-1
    return k*log2+atanh2(x-2**k,x+2**k)
def expneg(x):
    a=Q;s=a
    for j in range(1,37):
        a=(-a*x)//(Q*j)
        s+=a
    return s
def band(n,j):
    mu,p,la,sp,semi=get(n)
    L=ln(n);J=L//Q+1
    assert J<=12 and j>=J and min(L%Q,Q-L%Q)>10**24
    def divs(m):
        a=[1]
        while m>1:
            z=int(sp[m]); a.extend([d*z for d in a])
            while m%z==0:m//=z
        return [(ln(d)*J,int(mu[d])) for d in a]
    A=0; count=0
    for m in range((n+3)//4,3*n//4+1):
        if gcd(m*(n-m),30)!=1:continue
        a,b=divs(m),divs(n-m)
        for x,u in a:
            for y,v in b:
                count+=1
                z=x+y
                def val(k):
                    h=max(0,z-k*L)
                    return h*h*(6*(J*L*z-2*x*y)-4*(J*L-z)*h-h*h)
                A+=u*v*(val(j)-val(j+1))
    assert count<10**8
    report('true delta '+str((n,j)),2*A,6*J**3*Q**3*n*L,-2)
def report(name,num,den,limit):
    w=num*10**8//den
    assert (w+2)*10<limit*10**9
    print(name,'in',w-1,w+2,'units 1e-8')
def low():
    n=10006; M=n-3
    mu,p,la,sp,semi=get(n); m=np.arange(2,n-1)
    rng=np.random.default_rng(61002+n)
    rng.choice([-1,1],p.sum());rng.choice([0.,2.],len(m))
    ids=np.flatnonzero((la[m]==0)&(la[n-m]==0)&(2*m<n))
    w=[1]*(n+1)
    for i,toss in zip(ids,rng.random(len(ids))):
        k=int(m[i]); w[k]=w[n-k]=4 if toss<.25 else 0
    assert all(w[k]==1 for k in range(2,n-1) if la[k] or la[n-k])
    def divs(x):
        a=[1]
        while x>1:
            z=int(sp[x]);a.extend([d*z for d in a])
            while x%z==0:x//=z
        return a
    c=[0]*n; b=[0]*n
    for k in range(2,n-1):
        if not w[k]:continue
        a=divs(k); r=divs(n-k)
        for d in a:
            c[d]+=w[k]*int(mu[d])
            for e in r:
                if d*e<n:b[d*e]+=M*w[k]*w[n-k]*int(mu[d])*int(mu[e])
    for d in range(1,n):
        if c[d]:
            for e in range(1,(n-1)//d+1):b[d*e]-=c[d]*c[e]
    assert sum(map(abs,b))<10**15
    t=atanh2(1,7);L=ln(n)
    total=0
    for k in range(1,n):
        if b[k]:
            u=t*ln(k)//L
            # t^2 K1(z) = 6 exp(-tz)-exp(-2tz) -63/16 +27/8*t(z-1)
            total+=b[k]*(6*expneg(u)-expneg(2*u)-63*Q//16+27*(u-t)//8)
    report('G84 Z0 10006',total*L**2,Q*t*t*M*M,-.1)
if __name__=='__main__':
    for n,j in [(100038,14),(100176,13),(10110,14)]:band(n,j)
    low()
