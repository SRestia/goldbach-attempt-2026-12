"""Integer checks for 19E-I. Each Fourier phase is tested via its numerator."""
from math import gcd, prod
from random import Random
from fractions import Fraction
from check_19 import divisors, affine

rng=Random(2026121319)

def to_mod(x,m):
    return x.numerator * pow(x.denominator,-1,m) % m

def cycle_slopes():
    count=common=nontrivial=parts=0
    for _ in range(33000):
        N=rng.choice([10,14,16,22,26,30,34,38])
        labels=rng.sample([a for a in range(5,60) if N%a and len(divisors(a))==2],8)
        p,q=labels[:4],labels[4:]
        P,Q,G=affine(p,q)
        if (Q-P)%N: continue
        d=(Q-P)//N
        ts=[v for v in divisors(abs(d)) if gcd(v,N*6)==1]
        t=rng.choice(ts)
        h=rng.choice([1,2,3,6])
        s=rng.choice([v for v in divisors(abs(d)*h) if 1<v<=600] or [1])
        e=gcd(s,h)
        ell=s//e
        R=t*ell//gcd(t,ell)
        assert d%R==0 and R*e==s*t//gcd(s,t)
        xi=d//R % e
        v0=rng.randrange(h)
        MM=N*R*e
        kap=(1-N*R*xi*pow(Q,-1,MM))%MM
        assert kap*Q%MM==P%MM
        Delta=R*xi*v0*pow(Q,-1,s)%s
        assert (kap-1)%ell==Delta%ell==0
        count+=1
        common+=int(gcd(t,s)>1)
        nontrivial+=int(Delta!=0 or kap%s!=1%s)
        y=[Fraction(p[i],q[i-1]) for i in range(4)]
        for k in range(4):
            v=rng.randrange(s)
            phase=0
            b=v
            for i in reversed(range(4)):
                b=b*pow(q[i],-1,s)%s
                phase=(phase+b)%s
                b=-p[i]*b%s
            assert b==kap*v%s
            phase=(phase-Delta*pow(kap,-1,s)*b)%s
            assert phase==(G-d*v0)*pow(Q,-1,s)*v%s
            # The conjugated product starts in (H D_q4)^{-1} coordinates.
            w=v*kap*pow(q[-1],-1,s)%s
            b=w
            c=0
            for i in reversed(range(4)):
                if i==3:
                    b=b*pow(kap,-1,s)%s
                    c=(c-Delta*q[-1]*b)%s
                c=(c+b)%s
                b=-to_mod(y[i],s)*b%s
            assert (b,c)==(w,phase)
        for first in range(4):
            for k in range(4):
                v=1
                a=Fraction(1)
                C=Fraction(1)
                for j in range(k):
                    i=(first-j)%4
                    a*=-y[i]
                    C+=a
                den=prod(q[(first-j-1)%4] for j in range(k))
                assert C*den!=0 and (C*den).denominator==1
                assert abs(C*den)<=sum(prod(p[(first-j)%4] for j in range(b))*
                                      prod(q[(first-j-1)%4] for j in range(b,k))
                                      for b in range(k+1))
                parts+=1
    print(f"Y39-Y40 and Y60 tuples={count} overlapping s,t={common} nontrivial boundary={nontrivial} Y46 numerators={parts}")

def fixed_point():
    M=1000000007
    assert len(divisors(M))==2
    count=closed=negative=endpoint=0
    for _ in range(9000):
        N=rng.choice([10,14,20,26,28,30,32,34])
        labels=rng.sample([a for a in range(3,44) if N%a and len(divisors(a))==2],8)
        p,q=labels[:4],labels[4:]
        P,Q,G=affine(p,q)
        if (Q-P)%N: continue
        d=(Q-P)//N
        a=rng.choice([x for x in range(1,180) if gcd(x,N)==1])
        v=Fraction(a)
        for x,y in zip(p,q):
            v=(N-x*v)/y
            negative+=int(v<0)
        E=G-d*a
        assert E==Fraction(Q,N)*(v-a) and abs(E)<M
        assert (E%M==0)==(v==a)
        count+=1
        closed+=int(E==0)
        t=rng.randrange(1,M)
        w=t
        phase=-a*t*pow(N,-1,M)%M
        for i in reversed(range(4)):
            w=w*pow(q[i],-1,M)%M
            phase=(phase+w)%M
            w=-p[i]*w%M
        phase=(phase+a*w*pow(N,-1,M))%M
        assert phase==E*pow(Q,-1,M)*t%M
        B=[Fraction(p[0])]+[Fraction(p[i],q[i-1]) for i in range(1,4)]+[Fraction(1,q[3])]
        for j in range(5):
            for left in (True,False):
                gamma,C=Fraction(1),Fraction(0)
                if left:
                    for i in reversed(range(j)):
                        C+=gamma
                        gamma*=-B[i]
                    z=C+gamma*a/N
                else:
                    for i in reversed(range(j+1,5)):
                        gamma*=B[i]
                        C+=gamma
                        gamma*=-1
                    z=C-Fraction(a,N)
                assert gcd(z.numerator,N)==1 and z and to_mod(z,M)!=0
                endpoint+=1
    print(f"Y61 and Y69 random words={count} negative real steps={negative} closed={closed} endpoint nonzero phases={endpoint}")

def genuine():
    rng=Random(191)
    M=1000000007
    total=0
    for N in [214,382,506,842,1214]:
        primes=[a for a in range(3,60) if N%a and len(divisors(a))==2]
        rows={}
        for p in primes:
            for q in primes:
                for a in range(1,N//p+1):
                    c,t=divmod(N-p*a,q)
                    if not t and c>0 and gcd(a*c,N)==1:
                        rows.setdefault(a,[]).append((c,p,q))
        for a in rows:
            for b,p,q in rows[a]:
                for c,r,s in rows[b]:
                    for d,t,u in rows[c]:
                        if len({p,q,r,s,t,u})<6: continue
                        for e,v,w in rows[d]:
                            if e!=a or len({p,q,r,s,t,u,v,w})<8: continue
                            P,Q,G=affine((p,r,t,v),(q,s,u,w))
                            assert G*N==(Q-P)*a and (Q-P)%N==0
                            j=rng.randrange(1,M)
                            assert (G*pow(Q,-1,M)-a*pow(N,-1,M)+P*pow(Q,-1,M)*a*pow(N,-1,M))*j%M==0
                            total+=1
    print(f"Y69 exact positive integer returns={total}")

if __name__=="__main__":
    cycle_slopes()
    fixed_point()
    genuine()
