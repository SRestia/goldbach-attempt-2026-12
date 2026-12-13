"""Exact checks for affine cycles, midpoint inequality and local factors in 19A-D."""
from collections import defaultdict, Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd, isqrt, prod
from random import Random

rng=Random(1920261213)

@lru_cache(maxsize=None)
def divisors(n):
    return sorted({d for i in range(1,isqrt(n)+1) if n%i==0 for d in (i,n//i)})

@lru_cache(maxsize=None)
def mobius(n):
    return 1 if n==1 else -sum(mobius(d) for d in divisors(n) if d<n)

def ram(s,a):
    return sum(d*mobius(s//d) for d in divisors(gcd(s,a)))

def affine(p,q):
    P=Q=1
    G=0
    for a,b in zip(p,q):
        G=Q-a*G
        Q*=b
        P*=a
    return P,Q,G

def group(p,q,N,D,h):
    m=N*D
    M=D*h
    a,b=1,0
    for x,y in zip(p,q):
        z=pow(y,-1,m)
        a=-x*z*a % m
        b=(1-x*b)*z % M
    return a==1%m and b==0

def cycles(N):
    primes=[a for a in range(3,60) if len(divisors(a))==2 and N%a]
    by_c=defaultdict(list)
    K=Counter()
    for p,q in product(primes,repeat=2):
        for a in range(1,N//p+1):
            c,t=divmod(N-p*a,q)
            if c>0 and t==0 and gcd(a*c,N)==1:
                K[a,c]+=1
                by_c[c].append((a,p,q))
    two=defaultdict(list)
    for c,edges in by_c.items():
        for (a,p,q),(b,u,v) in product(edges,repeat=2):
            two[a,b].append((c,p,q,v,u))
    total=sum(len(row)**2 for row in two.values())
    V=sorted(by_c)
    exact=sum(sum(K[a,c]*K[b,c] for c in V)**2 for a,b in two)
    assert total==exact
    count=0
    items=[]
    for (a,b),edges in two.items():
        for (c,p,q,v,u),(d,s,t,k,j) in product(edges,two[b,a]):
            if len({p,q,v,u,s,t,k,j})<8:
                continue
            count+=1
            if len(items)<800 or rng.randrange(count)<800:
                if len(items)==800:
                    items.pop(rng.randrange(800))
                items.append(((p,v,s,k),(q,u,t,j),(a,c,b,d)))
    for p,q,expected in items:
        P,Q,G=affine(p,q)
        D,rem=divmod(Q-P,N)
        assert not rem and D and G==D*expected[0]
        for j,a in enumerate(expected):
            assert affine(p[j:]+p[:j],q[j:]+q[:j])[2]==D*a
        assert sum(mobius(h)*group(p,q,N,abs(D),h) for h in divisors(N))==1
    print(f"N={N} edges={sum(K.values())} trace4={total} distinct={count} validated={len(items)}")

def rejection():
    # Include tuples that do not close, also when N and D have common factors.
    primes=[a for a in range(3,47) if len(divisors(a))==2]
    count=0
    nonunit=0
    for _ in range(35000):
        N=rng.choice([10,14,16,20,22,26,28,30,32,34,36,38,40])
        p,q=(lambda w:(w[:4],w[4:]))(rng.sample([a for a in primes if N%a],8))
        P,Q,G=affine(p,q)
        if (Q-P)%N: continue
        D=(Q-P)//N
        good=all(affine(p[j:]+p[:j],q[j:]+q[:j])[2]%D==0 and
                 gcd(affine(p[j:]+p[:j],q[j:]+q[:j])[2]//D,N)==1 for j in range(4))
        assert good==(G%D==0 and gcd(G//D,N)==1)
        assert good==sum(mobius(h)*group(p,q,N,abs(D),h) for h in divisors(N))
        count+=1
        nonunit+=int(gcd(D,N)>1)
    print(f"Y6-Y8 random N|(Q-P) tuples={count} gcd(N,D)>1 cases={nonunit}")

def transpose(K):
    return [list(row) for row in zip(*K)]

def mul(A,B):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]

def power(A,r):
    return A if r==1 else mul(A,power(A,r-1))

def tr(A):
    return sum(row[i] for i,row in enumerate(A))

def moment(A,r):
    return tr(power(mul(A,transpose(A)),r))

def midpoint():
    for _ in range(600):
        m,n,r=rng.randrange(1,7),rng.randrange(1,7),rng.randrange(2,7)
        K,R=([ [rng.randrange(-5,6) for j in range(n)] for i in range(m)] for _ in range(2))
        S=[[a+b for a,b in zip(x,y)] for x,y in zip(K,R)]
        D=[[a-b for a,b in zip(x,y)] for x,y in zip(K,R)]
        fk,fr,fs,fd=[moment(A,r) for A in (K,R,S,D)]
        mixed=tr(mul(power(mul(R,transpose(R)),r-1),mul(K,transpose(R))))
        assert fs+fd<=2**(2*r-1)*(fk+fr)
        assert fs>=2**(2*r)*(fr+r*(mixed-fr))
        assert fd<=2**(2*r-1)*(fk-fr-2*r*(mixed-fr))
    print("midpoint and tangent exact integer matrix checks=600")

def local(p,n,a):
    # Samples all residues at precision p^(a+1), including simultaneous
    # N divisibility and the bad class.  b=0,1.  Local N=p^a.
    N=p**a
    M=N*p
    units=[v for v in range(M) if v%p]
    values=Counter()
    count=0
    for word in product(units,repeat=2*n):
        x,y=word[:n],word[n:]
        count+=1
        P,Q,G=affine(x,y)
        if (Q-P)%N: continue
        d=(Q-P)//N
        values[0,0]+=N*p
        if d%p==0:
            values[1,0]+=N*p*ram(p,G)
        classes=set()
        for j in range(n):
            pp,qq,gg=affine(x[:j],y[:j])
            classes.add(-N*gg*pow((-1)**j*pp,-1,p)%p)
        values[0,1]+=N*len(classes)
        values[1,1]+=N*sum(ram(p,G-d*v) for v in classes)
    A={k:F(v,count*p) for k,v in values.items()}
    assert A[0,0]==(F(p,p-1) if a else 1)
    assert A[1,0]==F(1,(p-1)**n)
    good=A[0,0]+A[1,0]-A[0,1]-A[1,1]
    assert good==(1 if a else F(p-2,p-1)**n)
    print(f"p={p} steps={n} ordN={a} words={count} local good={good}")

def ramanujan():
    checks=0
    for d in [1,-1,2,-4,15,-27,36,60,-105]:
        for h in [1,2,3,6,10,15,30]:
            for _ in range(30):
                G=rng.randrange(-2000,2001)
                v=rng.randrange(h)
                total=sum(ram(s,G-d*v) for s in divisors(abs(d)*h))
                assert total == abs(d)*h*int(G%d==0 and (G//d-v)%h==0)
                checks+=1
    print(f"Y17 exact Ramanujan checks={checks}")

if __name__=="__main__":
    for N in (214,382,506,842,1214):
        cycles(N)
    rejection()
    midpoint()
    ramanujan()
    for p,n,a in [(2,4,1),(2,2,3),(3,4,0),(3,2,1),(5,4,0),(5,2,1),(7,2,0)]:
        local(p,n,a)
