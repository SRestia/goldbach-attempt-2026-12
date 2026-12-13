"""Finite checks for signed 29. Deterministic diagnostics only."""
from math import gcd,lcm
from collections import Counter
from random import Random

def inv(a,n):
    return pow(a,-1,n)

def repeated(n):
    ans=1
    p=2
    while p*p<=n:
        j=1
        while n%p==0:
            n//=p
            j*=p
        if j>p:
            ans*=j
        p+=1
    return ans

def supported(n,p):
    d=1
    while (t:=gcd(n,p))>1:
        n//=t
        d*=t
    return d

def equal_phase(u,m,v,n):
    assert (u*n-v*m)%(m*n)==0

def test_first(seed, trials):
    rng=Random(seed)
    counter=Counter()
    for _ in range(trials):
        m,u,v,s,k,h=[rng.randrange(1,b) for b in (91,43,47,47,23,40)]
        if rng.getrandbits(1):
            k=-k
        mp=m+k*u
        if mp<=0 or gcd(v,s)*gcd(m,u*v)*gcd(mp,s)>1:
            continue
        N=2*rng.randrange(1,1001)
        if gcd(N,m*mp*u*v*s)>1:
            continue
        g=gcd(m,k)
        d=supported(m,abs(k))
        w=m//d
        ell=k//g
        r=mp//g
        # Reference class n mod uvs from two CRT constraints.
        n=N*inv(m,u*v)%(u*v)
        n+=u*v*((N*inv(mp,u*s)-n)//u*inv(v,s)%s)
        assert (m*n-N)%(u*v)==(mp*n-N)%(u*s)==0
        # mirror 17 (9)
        L=m*u*v*s
        lhs=n*h*m
        rhs=N*h - N*h*ell*inv(d*r*v,w*s)*(L//(w*s)) - N*h*inv(u*v*w*s,d)*(L//d)
        assert (lhs-rhs)%L==0
        c=supported(repeated(s),abs(ell))
        S=s//c
        t0=-N*h*ell
        lhs=t0*inv(d*r*v,w*s)
        rhs=t0*c*inv(d*c*r*v,w*S)+t0*w*S*inv(d*r*v*w*S,c)
        assert (lhs-rhs)%(w*s)==0
        assert all(gcd(a,b)==1 for a,b in [(d//g,ell),(c,w*S),(r,c),(S//gcd(S,ell),ell)])
        counter['first']+=1
        if d>g:
            counter['d>g']+=1
        if c>1:
            counter['c>1']+=1
        if k<0:
            counter['k<0']+=1
    return counter

def test_second(seed,trials):
    rng=Random(seed)
    counter=Counter()
    for _ in range(trials):
        w,ell,d0,d,A,B,N,R,j=[rng.randrange(1,b) for b in (18,23,12,7,13,31,501,14,14)]
        if rng.getrandbits(1):
            ell=-ell
        if rng.getrandbits(1):
            j=-j
        if rng.getrandbits(1):
            R=-R
        a=gcd(ell,B)
        B0=B//a
        p=d*A*a
        D=B0*w
        if gcd(d*A,w*B)*gcd(d0*w,ell)*gcd(B0,ell)>1:
            continue
        # Compare complete Poisson coefficients exactly as multisets
        # of fractions, without evaluating the complex exponentials.
        old=[]
        new=[]
        for u in range(D):
            r=d0*w+ell*u
            if gcd(r,B*w)>1:
                continue
            old.append((N*(ell//a)*R*inv(d*A*r,D)+j*u)%D)
        for z in range(D):
            if gcd(z,D)>1:
                continue
            new.append((N*R*inv(p*z,D)+j*z-j*d0*w*inv(ell,B0))%D)
        assert sorted(old)==sorted(new)
        counter['second']+=1
        if a>1:
            counter['a>1']+=1
        if B0==1:
            counter['B0=1']+=1
        if gcd(w,B)>1:
            counter['gcd(w,B)>1']+=1
    return counter

if __name__=='__main__':
    print('29.4 and c-splitting:', dict(test_first(10053,900000)))
    print('29.11 full multisets:', dict(test_second(9003,100000)))
