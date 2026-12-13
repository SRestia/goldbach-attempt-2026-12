"""Finite checks for the exponent identities and restricted counts in 18A."""
from collections import Counter
from fractions import Fraction as F
from math import gcd
from random import Random


theta=F(7,64)
rng=Random(1820261212)


def exponents():
    total=0
    for i in range(1,125):
        r=F(i,1000)
        for j in range(2*i,334):
            l=F(j,1000)
            k=F(1,2)+r-l
            F0=-F(1,2)+r/2+3*l/2+theta
            F1=-F(1,2)+r+3*l/2+theta/2+max(0,F(1,8)-l/2)
            F2=-F(1,2)+3*r/2+3*l/2+max(0,F(1,4)-l)+max(0,l/4-r)
            assert F0==theta+r+(r+l)/2-k
            assert F1==theta/2+2*r+l/2-k+max(F(0),F(1,2)-2*l)/4
            assert F2==5*r/2+l/2-k+max(F(0),F(1,2)-2*l)/2+max(0,l/4-r)
            assert max(F0-theta,F0+2*r-3*l/2) <= max(F0-theta,theta-F(3,16))
            if l==F(1,4):
                assert (F2<0)==(r<F(1,12))
            if F(23,100)<=l<=F(27,100) and r<=F(4,100):
                assert F1<=-F(1,3200)
            total+=1
    print("18A X1 exponent triples",total)


def counts():
    total=0
    largest=0
    for _ in range(2800):
        s=rng.randrange(2,38)
        H=s+rng.randrange(1,12)
        L=rng.randrange(2*s,8*s)
        l1=rng.randrange(L,2*L-s)
        if gcd(l1,s)!=1:
            continue
        l2=l1+rng.randrange(1,(2*L-1-l1)//s+1)*s
        g=gcd(l1,l2)
        e1,e2=rng.choice([3,5]),rng.choice([3,5])
        b,bp=e1*l2//g,e2*l1//g
        Z0=H*3*L/g
        hset=[h for h in range(-H,H+1) if h!=0]
        zs=Counter(abs(h*b-k*bp) for h in hset for k in hset)
        zs.pop(0,None)
        Z=1
        while Z<=max(zs):
            w=rng.choice([1,2,5,11,rng.randrange(1,2*Z+1)])
            z2=sum(t*t for z,t in zs.items() if Z<=z<2*Z and z%w==0)
            rhs=H*(Z/Z0)**0.25+(H*Z)**0.25
            ratio=w**0.25*z2**0.5/rhs
            largest=max(largest,ratio)
            assert ratio<40
            total+=1
            Z*=2
    print("18A X5 finite restricted counts",total,"largest ratio",largest)


if __name__=="__main__":
    exponents()
    counts()
