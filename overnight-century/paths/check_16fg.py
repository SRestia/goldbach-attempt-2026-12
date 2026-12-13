"""Finite checks for 16F–G. Exponent variables in this file are logarithms."""
from math import gcd
from random import Random
from functools import lru_cache

rng=Random(1616202612)
mod=1000000007


def primes(n):
    p=2
    while p*p<=n:
        if n%p==0:
            j=0
            while n%p==0:
                j+=1
                n//=p
            yield p,j
        p+=1
    if n>1:
        yield n,1


def mobdiv(n):
    ans=[(1,1)]
    for p,j in primes(n):
        ans+= [(d*p,-a) for d,a in ans]
    return ans


@lru_cache(maxsize=30000)
def la(n):
    res=1
    for p,j in primes(n):
        t=(p**2+37*p+18)%mod
        x,y=1,t
        for _ in range(j):
            x,y=y,(t*y-x)%mod
        res=(res*x)%mod
    return res


def orient(W,i,j):
    ans={}
    for d,a in mobdiv(gcd(i,W*j)):
        e=gcd(W,d)
        h=d//e
        assert i%(e*h)==0 and W%e==0 and j%h==0 and gcd(h,W)==1
        val=a*la(i//(e*h))*la((W//e)*(j//h))
        ans[h]=(ans.get(h,0)+val)%mod
    return ans


def test_hec():
    n=0
    for _ in range(25000):
        W,i,j=[rng.randint(1,1000) for _ in range(3)]
        i*=rng.randint(1,11)
        j*=rng.randint(1,11)
        a=orient(W,i,j)
        assert a==orient(W,j,i)
        assert sum(a.values())%mod==la(W*i*j)
        n+=len(a)
    return n


def test_exps():
    counts=[0,0,0,0]
    for _ in range(180000):
        V=rng.randint(20,480)
        K=rng.randint(1,V//2)
        x=rng.randint(0,K)
        y=rng.randint(0,K-x)
        A=2*V-x
        B=2*V-y
        a=rng.randint(0,K)
        w,t=[rng.randint(0,K) for _ in range(2)]
        J=B+K-a-rng.randint(0,K)
        I=J-w-t
        Y=w+2*I-A-B
        if Y<=0:
            continue
        counts[0]+=1
        assert Y<=2*K+x-y-2*a-w-2*t
        assert Y+2*K<=I
        F=max(0,4*K-V)
        if Y>F:
            u1=rng.randint(0,Y-F)
            u2=rng.randint(0,Y-F-u1)
            u1,u2=sorted((u1,u2))
            h=rng.randint(0,I-u2)
            if h<=I-u2-2*K:
                assert u1-h<=K+x
                counts[1]+=1
            else:
                assert u2-h<=K+x
                counts[2+(3*K<V)]+=1
        # W47 and W50 after suppressing I², u1u2.
        assert max(0,4*K-B)+6*K+B-2*A+max(3*Y,4*K+2*x-2*t+Y)<=12*K+5*x-2*V
        assert w+8*K+2*Y-A-B<=6*K+3*x-V
        assert 4*J-A-B<=B-a+3*K+J+x
    return counts


if __name__=='__main__':
    print('Hecke identities grouped by h',test_hec())
    print('W40 and W46 cases incl W47,W50,W51',test_exps())
