"""Independent small modulus tests for I14."""
from cmath import exp, pi
from itertools import product
from collections import Counter
from math import gcd, prod
from random import Random
from functools import cache
R=Random(137)
def e(d,n):return exp(2j*pi*(n%d)/d)
def inv(x,d):return pow(x,-1,d)
@cache
def units(d):return [i for i in range(d) if gcd(i,d)==1]
def direct(d,c,h,u=1):
    U=units(d)
    return (sum(e(d,u*(x*h[0]+y*h[1]+inv(x*y,d)*c*h[2])) for x,y in product(U,repeat=2)),
            prod(sum(e(d,u*t*x) for x in U) for t in h)/len(U))
@cache
def kl(p,x):return direct(p,x,(1,1,1))[0]/p
def decomp(d,c,h):
    P=[p for p in range(2,d+1) if d%p==0 and d%(p*p) and all(p%j for j in range(2,p))]
    s=d//prod(P)
    A,B=direct(s,c,h,inv(d//s,s))
    for p in P:
        j=sum(t%p==0 for t in h)
        if j:
            A*=(-(p-1))**(j-1)
            B*=(-(p-1))**(j-1)
        else:
            A*=p*kl(p,(c*inv(d//p,p)**3*prod(h))%p)
            B*=-1/(p-1)
    return A,B
tests=0
for d in [3,5,6,7,9,10,12,15,17,18,20,21,25,28,30,35,36,42,45,50,60,63]:
    for _ in range(160):
        c=R.choice(units(d))
        h=tuple(R.randrange(d) for _ in range(3))
        if _%11==0:h=(h[0],0,h[2])
        A,B=direct(d,c,h)
        AA,BB=decomp(d,c,h)
        assert abs(A-AA)+abs(B-BB)<1e-7
        if 0 in h:assert abs(A-B)<1e-7
        tests+=1
print('CRT frequencies',tests)
tests=0
for d in range(2,14):
    for _ in range(6):
        c=R.choice(units(d))
        box=[range(x,x+1+R.randrange(2*d)) for x in [R.randrange(d)+1 for i in range(3)]]
        lhs=sum(((prod(x)-c)%d==0)-(gcd(prod(x),d)==1)/len(units(d)) for x in product(*box))
        V=[[sum(e(d,-h*x) for x in arr)/d for h in range(d)] for arr in box]
        rhs=0j
        for h in product(range(1,d),repeat=3):
            AA,BB=decomp(d,c,h)
            rhs+=(AA-BB)*prod(V[i][h[i]] for i in range(3))
        assert abs(lhs-rhs)<1e-7
        tests+=1
print('Threefold Fourier rectangles',tests)
count=bad=good=0
for d in range(3,701):
    X=[x for x in range(1,int(2*d**.506)+1) if gcd(d,x)==1]
    A=Counter()
    for x,y in product(X,repeat=2):
        a=(inv(x,d)-inv(y,d))%d
        A[a]+=1
        t=min(range(1,int(d**.75)+1),key=lambda r: min(a*r%d,-a*r%d))
        l=(a*t+d//2)%d-d//2
        assert abs(l)<=2*d**.25+1
        if not l:
            assert gcd(a,d)>=d**.25-1e-8
            bad+=1
            continue
        k,r=divmod(l*x*y+t*(x-y),d)
        assert r==0
        assert (l*x-t)*(l*y+t)==l*k*d-t*t!=0
        good+=1
    E=sum(s*s for s in A.values())
    for t in [1,2,3,5,7,8,d]:
        S=sum(e(d,t*inv(x*y,d)) for x,y in product(X,repeat=2))
        assert abs(S)**8<=(1+1e-8)*len(X)**8*d*gcd(t,d)*E**2
        count+=1
print('Energy bounds',count,'nonzero factors',good,'large-gcd pairs',bad)

