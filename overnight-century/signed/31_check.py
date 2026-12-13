"""One exact finite test of (V6)-(V7) with arbitrary common factors."""
from collections import Counter
from functools import lru_cache
from math import gcd
from random import Random
from fractions import Fraction

def mobius(n):
    ans=1
    for p in range(2,n+1):
        if n%p==0:
            n//=p
            ans=-ans
            if n%p==0:
                return 0
    return ans

def divs(n):
    return [i for i in range(1,n+1) if n%i==0]

@lru_cache(None)
def inverses(D):
    return [(z,pow(z,-1,D)) for z in range(D) if gcd(z,D)==1]

def add(S,m,n,D,D0,w=1):
    assert D0%D==0
    for z,t in inverses(D):
        S[(m*t+n*z)%D*(D0//D)]+=w

def trial(p,r,m,n,j,D,sgn,counter):
    old=Counter()
    mid=Counter()
    new=Counter()
    Q=p*r
    add(old,m*n*pow(p,-1,D),sgn*j,D,D)
    for a in divs(gcd(m,n,D)):
        for v in divs(gcd(n//a,j,D//a)):
            D1=D//(a*v)
            w=1
            j1=j//v
            while (t:=gcd(j1,Q))>1:
                w*=t
                j1//=t
            n1=n*w//(a*v)
            M1=m//a
            add(mid,M1*pow(p,-1,D1),sgn*n1*j1,D1,D,mobius(a)*a*v)
            for b in divs(gcd(n1,j1,D1)):
                for u in divs(gcd(j1//b,M1,D1//b)):
                    l=m//(a*u)
                    j2=j//(v*w*b*u)
                    n2=w*n//(a*v*b)
                    D2=D//(a*v*b*u)
                    assert (a*v*b*u)*D2==D and n%(a*v*b)==0
                    assert j2*l*n2*D*D==m*n*j*D2*D2
                    assert gcd(l*j2,Q)==1 and gcd(p,D2)==1
                    assert D2%(r//gcd(r,v))==0
                    add(new,l*j2*pow(p,-1,D2),sgn*n2,D2,D,mobius(a)*mobius(b)*a*v*b*u)
                    for label,num in zip(['a','v','w','b','u'],[a,v,w,b,u]):
                        if num>1:
                            counter[label]+=1
    # The Selberg identity holds for roots of unity, so compare group
    # ring evaluations after reduction by the cyclotomic polynomial.
    for R in (mid,new):
        E=[R[z]-old[z] for z in range(D)]
        pol=cyclotomic(D)
        for i in range(D-1,len(pol)-2,-1):
            mul=E[i]
            for t,co in enumerate(pol):
                E[i-len(pol)+1+t]-=mul*co
        assert not any(E)
    counter['cases']+=1

@lru_cache(None)
def cyclotomic(n):
    f=[-1]+[0]*(n-1)+[1]
    for d in divs(n)[:-1]:
        pol=cyclotomic(d)
        out=[0]*(len(f)-len(pol)+1)
        for i in range(len(out)-1,-1,-1):
            out[i]=f[i+len(pol)-1]
            for j,co in enumerate(pol):
                f[i+j]-=out[i]*co
        assert not any(f)
        f=out
    return f

rng=Random(17718)
C=Counter()
for i in range(100000):
    p=rng.randint(1,20)
    D=rng.randint(1,60)
    r=rng.choice(divs(D))
    m,n,j=[rng.randint(1,80) for _ in range(3)]
    if gcd(p,D)>1 or gcd(m,r*p)>1:
        continue
    trial(p,r,m,n,j,D,rng.choice([-1,1]),C)
print('V6/V7 exact cyclotomic reductions:',dict(C))
theta=Fraction(7,64)
for A,Y in [(Fraction(51,100),Fraction(14,100)),(Fraction(53,100),Fraction(13,100)),(Fraction(55,100),Fraction(105,1000))]:
    d=2*A-1
    x=min(d,Y-d)
    print('V9:', A,Y,'positive margins',Y-d,(1-theta)*(1+x)/2-d-3*Y,(Fraction(3,8)-theta/2)*(1+x)-d-2*Y)
print('alpha supremum:',Fraction(1,2)+(Fraction(3,8)-theta/2)/6)
