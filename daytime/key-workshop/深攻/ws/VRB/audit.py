"""Independent VRB checks. Run in VRB with D:/anaconda/python.exe -B audit.py."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from math import isqrt, gcd, log, atan, pi, sqrt
from collections import Counter
from itertools import combinations
from pathlib import Path
import csv

getcontext().prec = 65


def constants():
    L = D(1000)
    gram = 6*20*2*10**7*L**D('-11.5') + 32*4*400*L**-36
    tail = 2*(40*L)**2*(-(L-(2*L).ln())/6+45+L/50).exp()*L**3
    assert gram < D('7.60e-26') and tail < D('7.99e-26')
    print("RW L^3 times projection, tail, 4+2", gram, tail, 4*gram+2*tail)
    r = 2/9
    h = 2*atan((1-r)/(2*sqrt(r)))/pi
    print("h, beta, gamma, transfer", h, 23/16+9/(16*h),
          (1-1681/1024*(1-h))/h, 10**(14*(1-h))*(3e-22)**h)
    a = D(3)/4
    print("single sieve corrected at 1/4", 2*(a*(1-a)+a*D(128).ln()).exp())
    print("p=2 u=1/2", .5**.5, .75)
    # Conservative rational endpoint checks, independent of last-place precision.
    N = D(4)*10**18
    assert D(42) < N.ln() < D("42.833") and D(2).ln() > D('.6931')
    for L, l2, b in [(N.ln(), D(2).ln(), 16+N.ln().ln()),
                     (D("42.833"), D(".6931"), D(20))]:
        e = 4*b/N.sqrt()**3+L**2/(l2*N.sqrt())+D(42)**-10
        pp = 2*L**3/(l2*N.sqrt())
        repl = 2*L*e+e**2
        print("RG powers, replacement, total", pp, repl, pp+repl)
        assert pp < D('.000114') and repl < D('.000115') and pp+repl < D('.000227')
    assert 10**5 < 42**13 and 8*D(32).ln() > 27
    print("middle base10 exponent", 90-1200*(D('1.5')-D(2).sqrt()))


def factor_table(n):
    f = [[] for _ in range(n+1)]
    for p in range(2, n+1):
        if not f[p]:
            a = p
            while a <= n:
                for x in range(a, n+1, a):
                    f[x].append(p)
                a *= p
    return f


def swap(f):
    # The changed rows have the same features v_d,Rv_d at every d<=Q.
    for n in range(1000, len(f), 4):
        w = int(n/(2*log(n)))
        Q = int((2*w+1)**(1/3))
        if Q**3 > 2*w+1 or (Q+1)**3 <= 2*w+1:
            continue
        rows = {}
        for i in range(n//2-w, n//2):
            k = len(f[i])
            if k not in (2, 3) or len(f[n-i]) != k:
                continue
            if all(f[x][0] == 2 and f[x][1] > Q and len(set(f[x])) == k
                   for x in (i, n-i)):
                rows[k] = i
            if len(rows) == 2:
                x, y = rows[2], rows[3]
                edge = [x, n-x, y, n-y]
                for d in range(1,Q+1):
                    assert len({j%d==0 for j in edge}) == 1
                old = [len(f[j])-1 for j in edge]
                new = [old[2], old[1], old[0], old[3]]
                assert sorted(old)==sorted(new)
                delta = Counter()
                for i in range(4):
                    delta[new[i]+new[i^1]] += 1
                    delta[old[i]+old[i^1]] -= 1
                assert dict(delta) == {2:-2, 3:4, 4:-2}
                print("RW swap n,w,Q,rows, factors, W*delta", n,w,Q,edge,[f[j] for j in edge],dict(delta))
                return
    raise AssertionError


def euler(f):
    # Logs are formal prime exponent vectors. Multiply the identity by 2 log r.
    # Use the linear positive part (all test integers are far from the transition).
    checked = nonsquare = 0
    for r in range(3,len(f)):
        primes = f[r]
        if len(set(primes)) < len(primes):
            nonsquare += 1
            continue
        terms = [(1,1,())]
        for p in primes:
            terms += [(d*p,-s,S+(p,)) for d,s,S in terms]
        mu = (-1)**len(primes)
        for p in primes:
            U = V = H = 0
            for d, s, S in terms:
                if d*d < r:
                    coeff = 1-2*int(p in S)
                    V += s*coeff
                    U += (-1)**(len(primes)-len(S))*coeff
                    H += s*coeff
            assert U==mu*H and V-U==2*int(len(primes)==1)
        checked += 1
    print("Euler squarefree checks, excluded nonsquarefree",checked,nonsquare)


def rotation(f):
    N = 65536
    A = Counter()
    for r in range(N//2+1,N):
        p = f[r]
        if (gcd(N,r)==1 and len(p)>1 and 11<p[0]<=121 and
                p[1]>2*p[0] and len(set(p))==len(p)):
            A[F((-1)**len(p),2),int(len(f[N-r])==1)] += 1
    t = sum(A.values())
    assert sum(A[s,b]*b for s,b in A)==419
    mean = sum(A[s,b]*s for s,b in A)/t
    def moment(g):
        return sum(k*g(s,b) for (s,b),k in A.items())
    def d(s,b):
        return (b-F(A[s,1],A[s,0]+A[s,1]))/4
    lam = moment(lambda s,b:d(s,b)**2)/moment(lambda s,b:(s-mean)**2)
    def new(s,b):
        return mean+((1-lam/4)*(s-mean)+d(s,b))/(1+lam/4)
    assert moment(new)==mean*t and moment(lambda s,b:new(s,b)**2)==F(t,4)
    assert all(s*new(s,b)>0 and F(2,5)<=abs(2*new(s,b))<=F(8,5) for s,b in A)
    print("rational rotation classes, lambda, sum, sumsq", dict(A),lam,mean*t,F(t,4))


def compare():
    def rows(p):
        with Path(p).open(encoding="utf-8-sig") as file:
            return list(csv.DictReader(file))
    old = rows("../G3DR/checks.csv")
    cur = rows("checks.csv")
    assert len(cur)==len(old)==4
    diff = max(abs(float(x["T_"+a])-float(y["old_"+b])) for x,y in zip(old,cur)
               for a,b in zip(["true","D5","fixed","flip"],["true","D5","fix","flip"]))
    assert diff<6.08e-14
    print("G3DR max discrepancy", diff)


if __name__ == "__main__":
    constants()
    table = factor_table(65536)
    swap(table)
    euler(table)
    rotation(table)
    compare()
