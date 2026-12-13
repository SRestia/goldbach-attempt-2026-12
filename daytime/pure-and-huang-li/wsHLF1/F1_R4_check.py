"""Finite tests of identities only, not the asymptotic bounds. No file I/O."""
from math import gcd, lcm, comb, log, isclose
from collections import defaultdict
from fractions import Fraction

def factors(n):
    result = []
    d = 2
    while d*d <= n:
        while n%d == 0:
            result.append(d)
            n //= d
        d += 1
    if n > 1:
        result.append(n)
    return result

def mu(n):
    p = factors(n)
    return (-1)**len(p) if len(p)==len(set(p)) else 0

def test_J10():
    marks = {3, 5, 7, 11, 13, 17, 19}
    checked = 0
    for n in range(1, 30001):
        if any(n % (p*p) == 0 for p in marks):
            continue
        g = set(factors(n)) & marks
        for r in [1,2,3,4]:
            left = mu(n)*sum((-1)**(j-1)*comb(len(g),j) for j in range(1,r+1))
            right = 0
            for p in g:
                w = len(set(factors(n//p)) & marks)
                right -= mu(n//p)*sum(Fraction((-1)**(j-1)*comb(w,j-1),j) for j in range(1,r+1))
            assert left == right
            checked += 1
    return checked

def test_J4():
    checked = 0
    for n in [60,98,128,210,462,1024,2310]:
        for s in range(3,14):
            for h in range(2,19):
                if gcd(s*h,n)>1:
                    continue
                for a in range(1,12):
                    for c in range(1,17):
                        g=gcd(c,n)
                        r=h*c//g
                        u=lcm(a,g)
                        for x in range(1,min(n//s+1,35)):
                            actual=x%a==0 and (n-x*s)%(h*c)==0
                            reduced=(x%u==0 and gcd(r,n//g)==1 and gcd(u//g,r)==1
                                     and (x//u*(u//g)*s-n//g)%r==0)
                            assert actual==reduced
                            if actual:
                                assert mu(x)==mu(u)*mu(x//u)*(gcd(u,x//u)==1)
                            checked+=1
    return checked

def test_J8():
    cells=0
    for N in [10000,20000,50000,65536,99998]:
        M=N**.5
        for q in range(int(.53*M),int(.91*M)):
            if not mu(q) or gcd(q,N)>1:
                continue
            group=defaultdict(list)
            for ell in range(int(.54*M),int(.94*M)):
                if len(factors(ell))!=1 or gcd(ell,N*q)>1:
                    continue
                d=N*pow(ell,-1,q)%q
                for d in range(d,int(.93*M),q):
                    if d<.5*M or d*ell>.85*N:
                        continue
                    k=(N-d*ell)//q
                    if not mu(d)*mu(q*k):
                        continue
                    a,c=gcd(d,6),gcd(k,6)
                    group[a,c].append((log(ell),mu(d//a),mu(k//c),mu(d)*mu(q*k)))
            for (a,c), rows in group.items():
                z=sum(w for w,*_ in rows)
                m1=sum(w*x for w,x,_,_ in rows)/z
                m2=sum(w*y for w,_,y,_ in rows)/z
                gamma=sum(w*(x-m1)*(y-m2) for w,x,y,_ in rows)/z
                assert isclose(sum(w*f for w,_,_,f in rows),
                               z*mu(q)*mu(a)*mu(c)*(gamma+m1*m2),abs_tol=1e-10)
                cells+=1
    return cells

if __name__ == "__main__":
    print("J10 cases",test_J10())
    print("J4 cases",test_J4())
    print("J8 cells",test_J8())

