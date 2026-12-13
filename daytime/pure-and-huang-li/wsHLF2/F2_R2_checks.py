"""Exact finite consistency checks for the F2 second report, not asymptotic proofs.
Run in this directory with D:/anaconda/python.exe -B F2_R2_checks.py.
"""
from fractions import Fraction as F
from itertools import product, combinations
from math import gcd, factorial, prod, lcm, log, isclose
from random import Random
from cmath import exp, pi
from F2_checks import arithmetic


def check_markers(divs, mu, bands):
    count = 0
    for k in range(1, len(mu)):
        if not mu[k]:
            continue
        occupied = [i for i, b in enumerate(bands) if any(k % p == 0 for p in b)]
        for K in [1, 2, 3]:
            res = F(0)
            for T in combinations(range(len(bands)), K):
                for P in product(*(bands[i] for i in T)):
                    a = prod(P)
                    if k % a:
                        continue
                    h = k // a
                    occ = [sum(h % p == 0 for p in b) for b in bands]
                    if any(occ[j] for j in range(max(T)) if j not in T):
                        continue
                    res += F(1, prod(1 + occ[i] for i in T))
            assert res == (len(occupied) >= K)
            count += 1
    return count


def check_rough(divs, mu, lam):
    count = 0
    for N in range(4, 2049, 2):
        W = 2 * 3 * 5 * 7
        rough = [gcd(k, W) == 1 for k in range(N)]
        for m in range(1, N):
            if not mu[m]:
                continue
            for q in divs[m]:
                k = m // q
                assert sum(mu[v] for v in divs[k] if W % v == 0) == rough[k]
                sm = [v for v in divs[k] if W % v == 0 and rough[k // v]]
                assert len(sm) == 1
                assert mu[q * sm[0] * (k // sm[0])] == mu[m]
                count += 1
    for n in range(1, len(mu)):
        if n % 2 == 0:
            continue
        for U, V in [(2, 15), (5, 13), (8, 3)]:
            lhs = lam[n] if n <= V else 0.0
            for d in divs[n]:
                if d <= U:
                    lhs += mu[d] * log(n // d)
                for ell in divs[n // d]:
                    lhs += ((d > U and ell > V) - (d <= U and ell <= V)) * mu[d] * lam[ell]
            assert isclose(lhs, lam[n], abs_tol=1e-9)
    return count


def check_lists():
    n = 0
    for primes in [(3, 5, 7, 11, 13, 17), (19, 23, 29, 31, 37, 41)]:
        V = sum(F(1, p) for p in primes)
        for J in range(1, 4):
            for a, b in combinations(primes, 2):
                free = [p for p in primes if p not in (a, b)]
                total = sum(F(1, prod(S)) for S in combinations(free, J))
                scaled = total * factorial(J + 1) / (V ** (J + 1) * V * (J + 1))
                ordered = sum(F(1, prod(S)) / V ** J
                              for S in product(free, repeat=J) if len(set(S)) == J)
                assert scaled * V ** 2 == ordered
                n += 1
    return n


def check_geometry(rng):
    n = off = 0
    for _ in range(40000):
        N = 2 * rng.randrange(10, 5000)
        u, v = rng.randrange(2, 500), rng.randrange(1, 500)
        if gcd(u, v) != 1:
            continue
        c = (-pow(v, -1, u)) % u
        d = (1 + c * v) // u
        j = (N * c + u - 1) // u
        r = j * u - N * c
        h = N * d - j * v
        assert 0 <= r < u and r == (N * pow(v, -1, u)) % u
        assert u * h + v * r == N
        z1, z2 = rng.randrange(-30, 31), rng.randrange(-30, 31)
        if gcd(z1, z2) != 1:
            continue
        tau = z1 - F(r * z2, u)
        x, y = z1 * u - z2 * r, z1 * v + z2 * h
        assert u * tau == x and v * tau + F(N * z2, u) == y
        assert u * y - x * v == N * z2
        if gcd(u, N) > 1:
            off += 1
        for p in (3, 5, 7, 11):
            if N % p == 0:
                continue
            line = z2 % p == 0 if u % p == 0 else (z1 - r * pow(u, -1, p) * z2) % p == 0
            assert line == (x % p == 0)
        n += 1
    return n, off


def check_edges(rng):
    n = 0
    for _ in range(20000):
        N = 2 * rng.randrange(10, 1500)
        a, b = rng.randrange(2, 45), rng.randrange(2, 45)
        if gcd(a, b) > 1:
            continue
        D = rng.randrange(1, 100)
        x, xp = rng.randrange(1, 75), rng.randrange(1, 75)
        y, yp = rng.randrange(1, 75), rng.randrange(1, 75)
        h = rng.randrange(-20, 21)
        if n % 2 == 0:
            x = xp = 1
            y, yp = N - a * h, N - b * h
        lhs = (D * b * x) * y - (D * a * xp) * yp
        right = ((N - x*y) % a == 0 and (N - xp*yp) % b == 0
                 and (N - x*y) // a == (N - xp*yp) // b)
        assert (lhs == D * N * (b - a)) == right
        n += 1
    return n


def check_phases(rng):
    count = 0
    for _ in range(50000):
        x, y = sorted(rng.sample(range(1, 200), 2), reverse=True)
        if gcd(x, y) > 1:
            continue
        w = rng.choice([i for i in range(1, x-y+1) if (x-y) % i == 0])
        s = (x - y) // w
        G = rng.randrange(1, 80)
        if s <= 1 or gcd(G, s*x*y) > 1:
            continue
        N, h = rng.randrange(1, 5000), rng.randrange(-10, 11)
        m = N * pow(G*x, -1, s) % s
        phase = F(h*N, G*x*s) + F(h*N*w*pow(y, -1, G*x), G*x)
        if G > 1:
            phase -= F(h*N*pow(s, -1, G)*pow(y, -1, G), G)
        assert (phase - F(h*m, s)).denominator == 1
        count += 1
    return count


def check_dispersion(rng):
    count = 0
    for _ in range(45000):
        m = rng.randrange(2, 128)
        r1, r2, s1, s2 = (rng.randrange(1, 50) for _ in range(4))
        if gcd(m, r1*r2*s1*s2) != 1 or gcd(r1*s1, r2*s2) != 1:
            continue
        w1 = rng.randrange(1, 500)
        w2 = w1 + m * rng.randrange(1, 10)
        A = rng.randrange(1, 1000)
        if gcd(A, m*r1*r2*s1*s2) != 1 or gcd(w1, m*r1*s1) > 1 or gcd(w2, m*r2*s2) > 1:
            continue
        def crt(i, j):
            M = m*i*j
            v1 = A * pow(w1, -1, m*i) % (m*i)
            return (v1 + m*i*((A*pow(w2, -1, j)-v1)*pow(m*i, -1, j) % j)) % M
        h, k = rng.randrange(-20, 21), rng.randrange(-20, 21)
        a, b = crt(r1, r2), crt(s1, s2)
        aphase = F(h*a, m*r1*r2) - F(k*b, m*s1*s2)
        delta = h*s1*s2 - k*r1*r2
        mphase = F(A*delta*pow(r1*r2*s1*s2*w1, -1, m), m)
        assert ((aphase - mphase)*lcm(r1, s1)*lcm(r2, s2)).denominator == 1
        count += 1
    return count


def check_balanced(divs, mu, lam, rng):
    n = crt_count = intervals = gcd_count = 0
    n2 = [0]+[sum(mu[d]*mu[i//d] for d in divs[i]) for i in range(1,len(mu))]
    for i in range(2, len(mu)):
        p = max(d for d in divs[i] if len(divs[d]) == 2)
        for T in [2, 5, 11, 17, 25, 41]:
            if i <= T*T or p*T < i:
                continue
            M0 = -sum(n2[t] for t in divs[i] if t<=T)
            L0 = log(i)*sum(mu[t] for t in divs[i] if t<=T)
            assert M0 == mu[i] and isclose(L0, lam[i], abs_tol=1e-10)
            n += 1
    for _ in range(30000):
        U, b, c, v, q = [rng.randrange(1, 50) for _ in range(5)]
        if gcd(U, q) != 1:
            continue
        W = lcm(c,v)
        V = q*lcm(b,W)
        G = gcd(U,V)
        f, D = gcd(U,W), gcd(b,W)
        g = gcd(b//D,U//f)
        assert G == f*g and gcd(b,W*(U//f)) == D*g
        assert F(G,U*V) == F(f*D*g,U*q*W*b)
        gcd_count += 1
        N = rng.randrange(1,999)*G
        x0 = (N//G)*pow(U//G,-1,V//G)%(V//G)
        x = x0+(V//G)*rng.randrange(-10,10)
        assert (N-U*x)%V == 0
        h = rng.randrange(-15,16)
        assert (F(h*x0,V//G)-F(h*G*U*x,U*V)).denominator == 1
        crt_count += 1
    for i in range(2, len(mu)):
        if not mu[i]:
            continue
        ps = [p for p in divs[i] if len(divs[p]) == 2]
        for A,B in [(3,9),(5,28),(7,50),(8,69),(11,128)]:
            r = 1
            choice = 0
            for p in ps:
                if r*p >= A:
                    if r*p <= B:
                        choice = r*p
                    elif p <= B:
                        choice = p
                    break
                r *= p
            assert bool(choice) == any(A <= t <= B for t in divs[i])
            if choice:
                assert i % choice == 0 and A<=choice<=B
            intervals += 1
    return n, crt_count, gcd_count, intervals


def check_densities():
    count = 0
    for p in (3,5,7,11,13,17,19):
        for target in range(1,p):
            pairs = list(product(range(p),repeat=2))
            assert sum(b and q*b%p!=target for q,b in pairs) == (p-1)**2
            assert sum(bool(q and b and q*b%p!=target) for q,b in pairs)==(p-1)*(p-2)
            count += 1
    return count


def check_double_fourier(mu,lam):
    P = 29
    e = [exp(2j*pi*n/P) for n in range(P)]
    fs = [sum(mu[d]*e[u*d%P] for d in range(3,13)) for u in range(P)]
    n = lines = shifts = 0
    for N in range(62,217,14):
        for q in (5,7,11,13):
            if gcd(q,N) != 1:
                continue
            y = N-q-2
            pts = [(d,k,mu[q]*lam[(N-q*k)//d])
                   for d,k in product(range(3,13),repeat=2)
                   if gcd(q,k)==1 and 0<N-q*k<=y and not (N-q*k)%d
                   and 2<=(N-q*k)//d<=14]
            if not pts:
                continue
            transform = [[sum(w*e[(-d*u-k*v)%P] for d,k,w in pts)
                          for v in range(P)] for u in range(P)]
            ans = sum(fs[u]*fs[v]*transform[u][v]
                      for u,v in product(range(P),repeat=2))/(P*P)
            assert abs(ans-sum(w*mu[d]*mu[k] for d,k,w in pts)) < 1e-9
            f = lambda x: mu[x%P] if 3<=x%P<=12 else 0
            for t in (-2,-1,0,1,2):
                rhs = 0.0
                lhs = 0j
                for d,k,w in pts:
                    ell = (N-q*k)//d
                    a,b = d-q*t,k+ell*t
                    assert a*ell+q*b == N and gcd(a,q)==1
                    rhs += w*f(a)*f(b)
                    lhs += w*sum(fs[u]*e[(-u*d+t*q*u)%P] for u in range(P))*sum(
                        fs[v]*e[(-v*k-t*ell*v)%P] for v in range(P))/(P*P)
                assert abs(lhs-rhs) < 1e-9
                shifts += 1
            for a,b in [(1,0),(0,1),(1,-1),(1,1),(2,3),(3,-2)]:
                projections = [0j]*P
                for d,k,w in pts:
                    c = a*d+b*k
                    if b:
                        assert b*N != q*c and (b*N-q*c)%d == 0
                    projections[c%P] += w*e[(-3*d-5*k)%P]
                rhs = P*sum(abs(v)**2 for v in projections)
                lhs = sum(abs(transform[(3+a*t)%P][(5+b*t)%P])**2 for t in range(P))
                assert isclose(lhs,rhs,rel_tol=1e-10,abs_tol=1e-9)
                lines += 1
            n += 1
    return n,lines,shifts


def check_pair_factoring(divs):
    n = 0
    for a in range(1, len(divs)):
        for E in (3,7,13,29):
            for e in divs[a]:
                if not E<e<=2*E:
                    continue
                for f in divs[a]:
                    if not E<f<=2*E:
                        continue
                    g = gcd(e,f)
                    u,v = e//g,f//g
                    w = a//(g*u*v)
                    assert gcd(u,v)==1 and g*u*v*w==a
                    assert w*E**2<=a*g and max(g,u)**2>=E
                    n += 1
    return n


def check_signed_moment(divs,mu):
    phi = [sum(gcd(i,a)==1 for i in range(a)) for a in range(96)]
    groups = inversions = 0
    for E in (4,9,22,41):
        for l in range(1,2*E+1):
            for A in (1,6,35):
                es = [e for e in range(E+1,2*E+1) if e%l==0 and gcd(e,A)==1]
                left = sum(F(mu[e]*mu[f],lcm(e,f)) for e in es for f in es)
                weights = {}
                for r in range(1,2*E+1):
                    a = lcm(l,r)
                    weights[a] = weights.get(a,0)+phi[r]
                assert all(w<=a for a,w in weights.items() if a<=2*E)
                right = sum(w*sum(F(mu[e],e) for e in es if e%a==0)**2
                            for a,w in weights.items() if a<=2*E)
                assert left==right
                groups += 1
    for A in (1,2,6,30,143):
        for n in range(1,2049):
            rhs = sum(mu[n//h] for h in divs[n] if pow(A,12,h)==0)
            assert rhs==mu[n]*int(gcd(n,A)==1)
            inversions += 1
    return groups,inversions


def check_centered_crt(divs, mu, rng):
    phi = [sum(gcd(a,n)==1 for a in range(n)) for n in range(30)]
    def primitive(h,delta):
        return sum(mu[h//d]*phi[d] for d in divs[h] if delta%d==0)
    def residual(N,F0,m,r):
        a = gcd(r,N)
        t = r//a
        ans = []
        for w in range(r):
            orig = int((m*w-N)%r==0)
            if a>F0 or w%a or gcd(w//a,t)!=1:
                ans.append(F(orig))
                continue
            part = sum(primitive(h,(m*w-N)//a) for h in divs[t] if h<=F0)
            ans.append(F(orig)-F(part,phi[t]))
        return ans
    total = crt = common = 0
    for _ in range(25000):
        N = 2*rng.randrange(1,500)
        m1,m2 = rng.sample(range(2,21),2)
        r1,r2 = rng.randrange(2,25),rng.randrange(2,25)
        if gcd(m1,N*r1)!=1 or gcd(m2,N*r2)!=1:
            continue
        F0 = rng.randrange(1,9)
        d = m1-m2
        g = gcd(r1,r2)
        e1,e2 = r1//g,r2//g
        g0 = g//gcd(g,N)
        a1,a2 = gcd(N,r1),gcd(N,r2)
        period = lcm(r1,r2)
        u = residual(N,F0,m1,r1)
        v = residual(N,F0,m2,r2)
        lhs = sum(u[w%r1]*v[w%r2] for w in range(period))/period
        rhs = F(g, r1*r2*phi[g0])*sum(primitive(h,d) for h in divs[g0] if h>F0 or min(a1,a2)>F0)
        assert lhs==rhs
        total+=1
        if N*d%g:
            continue
        C = N*(m1*pow(m2,-1,r2)-1)//g
        res = C*pow(e1,-1,m1*e2)%(m1*e2)
        assert (N+g*e1*res)%m1==0
        w0 = (N+g*e1*res)//m1
        assert (m1*w0-N)%r1==0 and (m2*w0-N)%r2==0
        assert (F(w0,period)-F(N,m1*period)-F(C*pow(e1,-1,m1*e2),m1*e2)).denominator==1
        assert (C*m2-N*d//g)%(m1*e2)==0
        common+=int(gcd(m1,m2)>1)
        crt+=1
    return total,crt,common


def check_exponents():
    f = lambda s: F(s,10000)
    assert f(65)+F(15,100)*f(9974)+F(7,10)*(f(5110)+f(5112))+f(5112)/4 == F(99945,100000)
    for m,lower in [(4370,5151),(4560,5230),(4850,5351),(4900,5372),(4990,5409),(5000,5413)]:
        delta=f(2)
        v=f(m)-delta
        u=(2-F(7,2)*v)/6-delta
        assert u+v==F(1,3)+5*f(m)/12-17*delta/12 > f(lower)
        assert F(7,2)*v+6*u==2-6*delta
        assert F(3,4)*v+u<f(m) and v+2*u<1
    for m,r,a,b in [(4560,5220,670,680),(4990,5410,421,424)]:
        assert r-a<m and 7*r+5*b<40000 and 3*r+b<4*m and r+b<10000
    t = lambda n: F(n,1000000)
    assert t(4240+12+1590)+F(3,2)*t(160000)-F(1,4)==-t(4158)
    assert t(4240+200+1060)+F(3,2)*t(251000)+F(7,64)-F(1,2)==-t(8625)
    assert F(7,2)*f(5280)+F(5,2)*f(560)-2+8*t(2)<-t(11000)
    assert F(7,2)*t(529990)+F(5,2)*t(57980)-2+8*t(2)==-t(69)
    assert F(3,4)*t(498946)+t(57980)-t(499000)+3*t(2)<-t(60000)
    return 14


def main():
    rng = Random(261212)
    mu, lam, divs = arithmetic(4096)
    print("squarefree marker tests", check_markers(divs, mu, [(2,3), (5,7), (11,13), (17,19)]))
    print("rough splitting & inversion", check_rough(divs, mu, lam))
    print("list weights", check_lists())
    print("primitive roots (all, nonunit u)", check_geometry(rng))
    print("incidence and signed determinant", check_edges(rng))
    print("BC reciprocal phase", check_phases(rng))
    print("dispersion CRT phase", check_dispersion(rng))
    print("balanced support, Poisson, rough gcd, selected divisor",check_balanced(divs,mu,lam,rng))
    print("local sieve densities",check_densities())
    print("two-dimensional inversion, projected lines, moving shifts",check_double_fourier(mu,lam))
    print("dyadic divisor-pair factorization",check_pair_factoring(divs))
    print("signed moment, local Euler inversion",check_signed_moment(divs,mu))
    print("low conductor average, reciprocal CRT, noncoprime subset",check_centered_crt(divs,mu,rng))
    print("exact exponent checks",check_exponents())
    print("OK")


if __name__ == "__main__":
    main()
