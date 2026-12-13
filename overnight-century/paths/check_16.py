"""Exact arithmetic diagnostics for the local identities in 16A–E."""
from fractions import Fraction as F
from math import gcd
from random import Random

rng = Random(6102208)


def mat(a,b,c,d):
    return (a,b,c,d)


def mul(X,Y):
    a,b,c,d=X
    x,y,z,w=Y
    return (a*x+b*z,a*y+b*w,c*x+d*z,c*y+d*w)


def adj(X):
    a,b,c,d=X
    return (d,-b,-c,a)


def det(X):
    a,b,c,d=X
    return a*d-b*c


def test_geometry():
    count=0
    for _ in range(25000):
        D=rng.randint(2,100)
        d=rng.randint(-200,200)
        if gcd(D,d)!=1:
            continue
        a=pow(d,-1,D)
        b=(a*d-1)//D
        m,n=rng.randint(1,100),rng.randint(1,100)
        x,y=F(rng.randint(-200,200),103),F(rng.randint(1,50),73)
        den=(D*x+d)**2+(D*y)**2
        re=((a*x+b)*(D*x+d)+a*D*y*y)/den
        im=y/den
        xx=x+F(d,D)
        v=F(m,n)*D**2*(xx**2+y**2)
        assert n*im==m*y/v
        assert n*re-m*x==F(n*a+m*d,D)-m*xx*(1+1/v)
        count+=1
    return count


def test_matrices():
    fricke=0
    cusp=0
    for _ in range(60000):
        p,B=[rng.randint(1,90) for _ in range(2)]
        if gcd(p,B)>1:
            continue
        y=pow(B,-1,p)
        x=(1-y*B)//p
        q=p*B
        W=mat(p,-y,q,p*x)
        assert det(W)==p
        a,b,c,d=[rng.randint(-80,80) for _ in range(4)]
        M=mat(a,b,q*c,d)
        for A in (W,adj(W)):
            X=mul(mul(A,M),adj(A))
            assert all(e%p==0 for e in X)
            assert X[2]%(q*p)==0 and det(X)==p*p*det(M)
            cusp+=1
        D=p
        c=B
        if gcd(a,c)>1:
            continue
        j=(-pow(a*D,-1,c))%c
        h=(1+a*D*j)//c
        G=mat(h,a,D*j,c)
        assert det(G)==1
        W=mat(0,-1,D,0)
        T=D*c*c
        L=mul(G,W)
        assert L==mat(a*D,-h,c*D,-D*j)
        for z in (F(2,503),F(452,301)):
            lhs=(L[0]*z+L[1])/(L[2]*z+L[3])
            rhs=F(a,c)-1/(T*(z-F(j,c)))
            assert lhs==rhs
        fricke+=1
    return cusp,fricke


def test_reciprocity():
    recip=0
    denom=0
    for _ in range(80000):
        B=rng.randint(1,300)
        k=rng.randint(1,300)
        d=rng.randint(1,70)
        w,t,A,d0=[rng.randint(1,59) for _ in range(4)]
        if gcd(k,B)>1:
            continue
        sign=(-1)**rng.randint(0,1)
        D=w*t*A*d0
        ell=k*sign
        phase=F(-D*pow(ell,-1,B),B)
        slow=F(-D,B*ell)
        fast=F(sign*D*pow(B,-1,k),k)
        assert (phase-slow-fast).denominator==1
        recip+=1
        q=B*d
        k1=k
        while gcd(k1,q)>1:
            k1//=gcd(k1,q)
        k2=k//k1
        e=gcd(q*q,rng.randint(1,q*q))
        new=F(sign*D*pow(B*k2,-1,k1)*e,k1)
        c=k1//gcd(k1,D)
        assert new.denominator==c
        j=(-pow(new.numerator*q,-1,c))%c
        assert gcd(j,c)==1
        denom+=1
    return recip,denom


def test_exponents():
    theta=F(7,64)
    def evaluate(g,d,k):
        v=d+k-g
        c=max(F(0),k-v/4)
        x=max(4*d+3*k-1-3*g,3*d+2*k-F(7,8)-2*g)+theta/2
        y=2*d+k-1-g+max(2*v,v+F(1,8))+theta/2
        assert x==y
        if 2*k<v:
            assert c<k/2
            assert k/2-v/2+3*theta*v<=c
            assert k/2-v+2*theta*v<=c
        return x+c,x+k/2
    assert evaluate(F('.5'),F('.6'),F('.01'))==(F(-1,3200),F(3,640))
    assert evaluate(F('.46'),F('.55'),F('.039'))[0]==F(-1,640)
    admissible=0
    improved=0
    for _ in range(40000):
        g=F(rng.randint(360,500),1000)
        d=F(rng.randint(500,610),1000)
        k=F(rng.randint(1,90),1000)
        if 2*k<d+k-g:
            x,y=evaluate(g,d,k)
            admissible+=1
            improved+=x<0<=y
    return admissible,improved


if __name__=='__main__':
    print('W4 geometry',test_geometry())
    print('W17 matrix and Wb3 Fricke',test_matrices())
    print('W6 reciprocity and Wb10 denominator',test_reciprocity())
    print('W26 exponents and strict additions',test_exponents())
