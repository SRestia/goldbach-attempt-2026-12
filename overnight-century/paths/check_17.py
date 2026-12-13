"""Finite diagnostics for 17A–17F. They do not prove asymptotic estimates."""
from math import gcd, lcm, pi, exp, sqrt
from cmath import exp as cexp
from random import Random

rng = Random(1720261212)


def unit(n):
    while True:
        x = rng.randrange(1, n+1)
        if gcd(x,n)==1:
            return x


def additive(x):
    return cexp(2j*pi*(x % 1))


def matrix(C,d):
    a=pow(d,-1,C)
    return a,(a*d-1)//C,C,d


def multiply(x,y):
    a,b,c,d=x
    u,v,w,t=y
    return a*u+b*w,a*v+b*t,c*u+d*w,c*v+d*t


def adj(x):
    a,b,c,d=x
    return d,-b,-c,a


def hnf(x,n,q):
    a,b,c,d=x
    assert a*d-b*c==n and c%q==0
    h=gcd(a,c)
    if c==0:
        s,t=a//h,0
    else:
        s=pow(a//h,-1,abs(c//h))
        t=(h-a*s)//c
    assert a*s+c*t==h
    return h,(b*s+d*t)%(n//h)


def cosets():
    tested=0
    for _ in range(1400):
        C,R=rng.randrange(1,42),rng.randrange(1,39)
        q=C*R
        W=R//gcd(C,R)
        n=rng.randrange(1,54)
        if gcd(n,q)>1:
            continue
        d=unit(C)
        old=adj(matrix(C,d))
        expected={(u,h) for u in range(1,n+1) if n%u==0 for h in range(n//u)}
        found=set()
        for u,h in expected:
            v=n//u
            d1=(u*u*pow(n,-1,R)*d)%R
            while gcd(d1,C)>1:
                d1+=R
            x=multiply(multiply(matrix(C,d1),(u,h*W,0,v)),old)
            found.add(hnf(x,n,q))
            tested+=1
        assert found==expected
    return tested


def signatures():
    tested=0
    for parity in [0,1]:
        for i in range(45):
            for j in range(44):
                coeff=(-1)**i+(-1)**(j+parity)
                assert (coeff==0)==((i+j)%2!=parity)
                tested+=1
    return tested


def poisson():
    # F(t,x)=exp(-pi*(t^2+x^2)), so the transform in M36 is explicit.
    delta=0.0
    for _ in range(1600):
        c=rng.randrange(1,35)
        cp=unit(c)+c*rng.randrange(0,2)
        D=rng.randrange(1,9)
        H=rng.randrange(2,16)
        R=rng.randrange(-2*H*c,2*H*c)
        r,rp=rng.randrange(D),rng.randrange(D)
        x=R/(H*c)
        k=cp/c
        start=round((r*c+rp*cp)/D)
        direct=dual=0j
        for h in range(-6*H,6*H+1):
            if (R+cp*h)%c:
                continue
            hp=(R+cp*h)//c
            direct+=additive((r*h+rp*hp)/D)*exp(-pi*((h/H)**2+(hp/H)**2))
        for l in range(start-7*c,start+7*c+1):
            b=(rp-D*l*pow(cp,-1,c))%(c*D)
            lam=D*l-r*c-rp*cp
            nu=lam*H/(D*c)
            transformed=exp(-pi*(x*x+nu*nu)/(1+k*k))/sqrt(1+k*k)
            dual+=H/c*additive(R*b/(c*D)+nu*k*x/(1+k*k))*transformed
        delta=max(delta,abs(direct-dual))
    assert delta<1e-10
    return delta


def new_cusps():
    tested=noncoprime=0
    for _ in range(2800):
        c=rng.randrange(2,331)
        cp=unit(c)
        D=unit(c*cp)%12+1
        if gcd(c*cp,D)>1:
            D=1
        Q=c*cp*rng.randrange(1,22)
        if gcd(Q,D)>1:
            continue
        q=D*Q
        e=unit(q)
        r,rp=rng.randrange(D),rng.randrange(D)
        t0=gcd(rp,D)
        seen=set()
        for lam in range(-c//3,c//3+1):
            if (lam+r*c+rp*cp)%D:
                continue
            l=(lam+r*c+rp*cp)//D
            b=rp-D*l*pow(cp,-1,c)
            a1=gcd(lam,c)
            s0=c//a1
            C=D//t0*s0
            assert gcd(e*b,D*c)==t0*a1
            A=e*b//(t0*a1)
            assert (A*t0*cp+e*(lam//a1))%s0==0
            R=q//C
            g=gcd(C,R)
            Rg=R
            while gcd(Rg,C)>1:
                Rg//=gcd(Rg,C)
            Rb=R//Rg
            W=R//g
            dl=Rg*pow(A*Rg,-1,C)
            C2=C*Rb//g
            assert (A*dl-1)%C==0 and C*W==C2*Rg
            assert R//gcd(dl,R)<=Rb
            key=(a1,(dl//Rg)%s0)
            assert key not in seen
            seen.add(key)
            tested+=1
            noncoprime+=int(gcd(a1,s0)>1 or g>1)
    return tested,noncoprime


def common_class():
    tested=shared=0
    for _ in range(18000):
        s=rng.randrange(1,24)
        e1,e2=rng.choice([2,3,5]),rng.choice([2,3,5])
        E=lcm(e1,e2)
        B=unit(s*E)
        c=unit(E)+rng.randrange(0,2)*E
        l1=unit(s*e1)
        l2=l1+s*rng.randrange(1,8)
        if gcd(l1*e1*l2*e2,c)>1 or gcd(l2,e2)>1:
            continue
        mu1,mu2=pow(l1,-1,s*e1),pow(l2,-1,s*e2)
        allu=[u for u in range(s*E) if (u*l1-B*c)%(s*e1)==0 and (u*l2-B*c)%(s*e2)==0]
        if e1==e2 and (l1-l2)%(s*e1)!=0:
            assert not allu
            continue
        mu=next(x for x in range(s*E) if (x-mu1)%(s*e1)==0 and (x-mu2)%(s*e2)==0)
        assert allu==[B*c*mu%(s*E)]
        D=lcm(l1,l2)
        t=unit(c)
        u=B*c*mu+s*E*t
        h1,h2=rng.randrange(-11,12),rng.randrange(-11,12)
        t1=(u-B*c*mu1)//(s*e1)
        t2=(u-B*c*mu2)//(s*e2)
        z=h1*e1*(D//l1)-h2*e2*(D//l2)
        assert (h1*pow(l1*t1,-1,c)-h2*pow(l2*t2,-1,c)-z*pow(E*D*t,-1,c))%c==0
        shared+=int(gcd(c,s)>1 or gcd(E,s)>1)
        tested+=1
    return tested,shared


if __name__=="__main__":
    print("17A M4 Taylor parity",signatures())
    print("17D M25 left cosets",cosets())
    print("17E M36 Gaussian Poisson max error",poisson())
    print("17E M37-38 frequencies, including noncoprime",new_cusps())
    print("17F common class and phase, including shared primes",common_class())
