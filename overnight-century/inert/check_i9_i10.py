"""Finite checks of I9's graph steps and I10's exact arithmetic identities."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import gcd, prod
from random import Random

rnd = Random(912540)

@lru_cache(None)
def factor(n):
    assert n>=1
    a=[]
    p=2
    while p*p<=n:
        while n%p==0:
            a.append(p)
            n//=p
        p+=1
    if n>1:a.append(n)
    return tuple(reversed(a))

def divs(n):
    ans=[1]
    for p,v in Counter(factor(n)).items():
        prev=ans[:]
        for h in range(1,v+1):
            ans.extend(d*p**h for d in prev)
    return ans

def chi(x,a):
    z=1
    for p in factor(a):
        w=pow(x,(p-1)//2,p)
        z*=(-1 if w==p-1 else w)
    return z

def collinear(P,Q,R):
    return (P[0]-Q[0])*(R[1]-Q[1])==(P[1]-Q[1])*(R[0]-Q[0])

def ok_grid(pairs):
    return all(not collinear(P,Q,R) or P[0]==Q[0]==R[0] or P[1]==Q[1]==R[1]
               for P,Q,R in combinations(pairs,3))

def grid_vectors():
    A,B=(1,2,4,9),(1,6,14,66)
    while not ok_grid(list(product(A,B))):
        B=tuple(rnd.sample(range(1,80),4))
    return A,B

def check_graphs():
    A,B=grid_vectors()
    full=list(product(A,B))
    ordinary_counter=Counter()
    for mask in range(1,1<<len(full)):
        E=[P for i,P in enumerate(full) if mask & (1<<i)]
        if any(n%2 for z in [0,1] for n in Counter(P[z] for P in E).values()): continue
        links={P:set() for P in E}
        for P,Q in combinations(E,2):
            if sum(collinear(P,Q,R) for R in E)==2:
                links[P].add(Q)
                links[Q].add(P)
        seen={E[0]}
        while True:
            new=seen.union(*(links[p] for p in seen))
            if new==seen:break
            seen=new
        assert len(seen)==len(E)
        ordinary_counter[len(E)]+=1
    print("even graphs with connected ordinary crossings", sorted(ordinary_counter.items()))

def check_i9():
    A,B=(0,1,3),(0,1,6)
    assert ok_grid(list(product(A,B)))
    for a in [43,47,53,55]:
        sums=0
        for x,y in product(range(a),repeat=2):
            K={(i,j):chi(x+i*y+j,a) for i in A for j in B}
            dots={(i,h):sum(K[i,j]*K[h,j] for j in B) for i in A for h in A}
            tr=sum(dots[i,h]*dots[h,k]*dots[k,i] for i,h,k in product(A,repeat=3))
            assert tr>=0
            sums+=tr
        by_graph=Counter()
        for I in product(A,repeat=3):
            for J in product(B,repeat=3):
                walk=tuple(sorted([(I[l],J[l]) for l in range(3)]+[(I[(l+1)%3],J[l]) for l in range(3)]))
                by_graph[walk]+=1
        total=0
        for walk,mult in by_graph.items():
            local=[sum(chi(prod(x+i*y+j for i,j in walk),p) for x,y in product(range(p),repeat=2)) for p in factor(a)]
            total+=mult*prod(local)
        assert total==sums
        print("I9 sixth trace CRT",a,len(by_graph),sums)

def pp(n): return factor(n)[0] if n>1 else 1
def pm(n): return factor(n)[-1] if n>1 else 10**40

def select(m,l,y,z):
    if min(m,l)<=y:return 0
    u,v=m//pp(m),l//pp(l)
    if u>1 and y>=pp(m)>=pp(l)>=pp(u) and pp(u)<=z and pp(v)<=pm(u) and m//pm(u)<=y:return 1
    if len(factor(l))==2 and y>=pp(m)>=pp(l)>=pm(l)>z and pp(u)<=pm(l):return 2
    return 0

def mu(n):
    fs=factor(n)
    return 0 if len(set(fs))<len(fs) else (-1)**len(fs)

def check_i10():
    stats=Counter()
    for y,z,start,H in [(23,5,2700,30000),(36,7,9200,50000)]:
        assert start>y*y*z and z*z>y
        @lru_cache(None)
        def expcoef(n,j):
            if j==0:return int(n==1)
            if n==1:return 0
            return sum(mu(d)*expcoef(n//d,j-1) for d in divs(n) if 1<d<=y)
        @lru_cache(None)
        def B(n):
            a=sum(mu(d) for d in divs(n) if d>y)
            assert a==int(n==1)-sum(mu(d) for d in divs(n) if d<=y)
            return a
        for n in range(1,y**3):
            F=sum(B(d)*B(n//d) for d in divs(n) if d>y and n//d>y)
            exact=sum(len(divs((n//d)//e))*mu(d)*mu(e) for d in divs(n) if d>y and n//d>y for e in divs(n//d) if e>y)
            assert F==exact
            dlog=sum(Fraction((-1)**j*expcoef(n,j),j) for j in range(1,len(factor(n))+1))
            ell=Fraction(1,len(factor(n))) if len(set(factor(n)))==1 else Fraction(0)
            assert ell==dlog-B(n)-Fraction(F,2), (n,ell,dlog,B(n),F)
            stats["corrected log identity"]+=1
        for n in range(start,min(y**3,start+H)):
            P=factor(n)
            if P[0]>y:continue
            assert len(P)>=3
            dlog=sum(Fraction((-1)**j*expcoef(n,j),j) for j in range(1,len(P)+1))
            hits=[(m,n//m,c) for m in divs(n) if (c:=select(m,n//m,y,z))]
            if P[2]<=z:
                m=P[0]
                for p in P[2:]:
                    m*=p
                    if m>y:break
                assert hits==[(m,n//m,1)]
                stats["small third"]+=1
            elif n//(P[1]*P[2])>y:
                l=P[1]*P[2]
                assert hits==[(n//l,l,2)]
                stats["large third selected"]+=1
            else:
                assert not hits
                target=Fraction(0)
                if len(P)==3:
                    target=Fraction({1:1,2:3,3:6}[len(set(P))],3)
                    stats["triple"]+=1
                else:stats["tiny remainder annihilated"]+=1
                assert dlog==target, (n,P,dlog,target)
    print("I10 canonical pairs and log masses",sorted(stats.items()))

def check_factorization():
    @lru_cache(None)
    def G(n):
        return prod(1+(p+v)%4 for p,v in Counter(factor(n)).items())
    @lru_cache(None)
    def inv(n):
        if n==1:return 1
        return -sum(G(d)*inv(n//d) for d in divs(n) if d>1)
    @lru_cache(None)
    def coeff(i,j):
        c=sum(G(e*f)*inv(i//e)*inv(j//f) for e in divs(i) for f in divs(j))
        if c:assert set(factor(i))==set(factor(j))
        return c
    for _ in range(5000):
        m,l=rnd.randrange(1,150),rnd.randrange(1,150)
        assert G(m*l)==sum(coeff(i,j)*G(m//i)*G(l//j) for i in divs(m) for j in divs(l))
    print("I46 checks 5000")

check_graphs()
check_i9()
check_i10()
check_factorization()

