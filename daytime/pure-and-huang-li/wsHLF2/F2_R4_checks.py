"""F2 R4. Finite identity checks, not tests of asymptotic cancellation.
Run: D:/anaconda/python.exe -B -X utf8 F2_R4_checks.py
Only Python's standard library is used. No file writes.
"""
from cmath import exp as cexp
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import exp, gcd, isqrt, lcm, pi, prod
from random import Random

rng = Random(20261212)
U = 500_000
spf = list(range(U+1))
for i in range(2, isqrt(U)+1):
    if spf[i] == i:
        for j in range(i*i, U+1, i):
            if spf[j] == j:
                spf[j] = i
mu = [0, 1] + [0]*(U-1)
base = [0]*(U+1)
for n in range(2, U+1):
    p = spf[n]
    v = n//p
    mu[n] = -mu[v] if v % p else 0
    if v == 1 or base[v] == p:
        base[n] = p  # Lambda(n) = log(p); store the formal basis label p.


@lru_cache(None)
def divs(n):
    assert n > 0
    a = [i for i in range(1, isqrt(n)+1) if n % i == 0]
    return tuple(a+[n//i for i in reversed(a) if i*i != n])


def interval(N):
    h = isqrt(N)
    return [d for d in range(1, h+1) if 9*N <= 16*d*d and 25*d*d <= 16*N]


def Krange(N):
    return [k for k in range(1, isqrt(N)+1) if 81*N <= 400*k*k and 144*k*k <= 49*N]


def check_reflection():
    # For every q compare P1 with R under epsilon_q = -mu(q).
    # Keep the Lambda coefficients as exact formal linear combinations of log p.
    counts = Counter()
    cases = [2*rng.randrange(2_000, U//2) for _ in range(400)]
    # Extra samples forcing a prime power or d=ell in the specified box.
    for ell in (49, 81, 121, 125, 169, 243, 289, 343, 361, 529, 625,
                47, 83, 127, 199, 307, 421, 503):
        for d in range(ell-2, ell+3):
            for q in range(ell-3, ell+4):
                k = 2*ell//3
                N = d*ell+q*(k+(d*ell+q*k) % 2)
                if N <= U and N%2 == 0:
                    cases.append(N)
    for N in sorted(set(cases)):
        I, K = interval(N), Krange(N)
        y = N-1 if N % 6 else rng.randrange(N//2, 2*N//3)
        Q = {q for q in I if mu[q] and gcd(q, N) == 1}
        P1, R = Counter(), Counter()
        # The two disjoint exceptions are genuine powers and prime diagonal.
        exc1, exc2 = Counter(), Counter()
        for q in Q:
            for d in I:
                for ell in I:
                    p = base[ell]
                    n = d*ell
                    m = N-n
                    if not p or n > y or gcd(n,N) != 1 or m % q:
                        continue
                    k = m//q
                    assert k in K
                    assert mu[q]*mu[m] == mu[k]*int(gcd(k,q)==1)
                    a = mu[d]*mu[k]*int(gcd(k,q)==1)
                    b = -mu[q]*mu[n]*mu[m]
                    P1[q,p] += a
                    if ell != p:
                        exc1[q,p] += a-b
                        counts["power"] += 1
                        counts["power_nonzero"] += int(a != b)
                    elif d == ell:
                        exc2[q,p] += a-b
                        counts["diagonal"] += 1
                        counts["diagonal_nonzero"] += int(a != b)
                    else:
                        assert a == b
                        counts["generic"] += 1
        for q,k in product(Q,K):
            n = N-q*k
            if n > y or gcd(n,N) != 1:
                continue
            for ell in divs(n):
                p = base[ell]
                if p and ell in I and n//ell in I:
                    R[q,p] -= mu[q]*mu[n]*mu[N-n]
        for key in P1.keys() | R.keys() | exc1.keys() | exc2.keys():
            assert P1[key] == R[key]+exc1[key]+exc2[key]
        counts["N"] += 1
    assert min(counts["power_nonzero"],counts["diagonal_nonzero"]) > 0
    return dict(counts)


def check_energy():
    # E4 with exact cutoff and no truncation.  Each coefficient C is an
    # integer linear probe of the formal Lambda weight to avoid round-off.
    tally = Counter()
    # These additional even N have explicit off-diagonal solutions in the
    # narrow box, which the smaller random examples rarely see.
    fixtures = (255124,190042,186458,290956,278674,307316,376760,
                275542,232198,388372,196604,386846,361606,413846)
    for N in sorted({2*rng.randrange(1000, 21000) for _ in range(320)})+list(fixtures):
        I, K = interval(N), Krange(N)
        y = N-1 if N in fixtures else rng.choice([N-1, rng.randrange(N//2, 2*N//3)])
        C = Counter()
        for d,ell in product(I,I):
            if d*ell<=y and gcd(d*ell,N)==1 and base[ell]:
                C[N-d*ell] += mu[d]*(base[ell]+3)
        C = {m:x for m,x in C.items() if x}
        ks = [k for k in K if mu[k] and gcd(k,N)==1]
        direct = sum(sum(mu[k]*C.get(q*k,0) for k in ks if gcd(k,q)==1)**2
                     for q in I if mu[q] and gcd(q,N)==1)
        expanded = 0
        for k1,k2 in product(ks,ks):
            g = gcd(k1,k2)
            for m1,c1 in C.items():
                if m1*k2 % k1 or not I[0]*k1 <= m1 <= I[-1]*k1:
                    continue
                m2 = m1*k2//k1
                if m2 not in C:
                    continue
                assert k2*m1 == k1*m2
                tally["cross"] += 1
                tally["nonintegral"] += int(m1%k1 != 0)
                tally["offdiag"] += int(k1 != k2)
                if m1%k1==0 and k1!=k2:
                    q = m1//k1
                    tally["valid_offdiag"] += int(mu[q]!=0 and gcd(k1*k2,q)==1)
                G = gcd(m1,m2)
                S = [s for s in divs(G) if G%(s*s)==0]
                for s,t1,t2 in product(S,divs(gcd(k1,G)),divs(gcd(k2,G))):
                    W = lcm(s*s,t1,t2)
                    left = m1%(W*g)==0 and m2%(W*g)==0
                    right = m1%k1==0 and (m1//k1)%W==0
                    assert left == right
                    tally["Wg"] += 1
                    if left:
                        expanded += mu[s]*mu[t1]*mu[t2]*mu[k1]*mu[k2]*c1*C[m2]
        assert direct == expanded
        tally["N"] += 1
    # Independently exercise the g,h coprimality inversion, including
    # false common-ratio cases with noninteger q and nontrivial W.
    for _ in range(8_000):
        k1,k2,z,W = (rng.randrange(1,b) for b in (90,90,120,12))
        g = gcd(k1,k2)
        m1,m2 = k1//g*z,k2//g*z
        target = mu[k1]*mu[k2]*int(m1%k1==0 and m1//k1%W==0)
        ans = 0
        for G in divs(g):
            if z%(W*G):
                continue
            for h in divs(g//G):
                a,b = k2//(G*h),k1//(G*h)
                assert a*m1 == b*m2
                if gcd(a*b,G*h)==1:
                    ans += mu[h]*mu[G*h]**2*mu[a]*mu[b]
        assert ans == target
        tally["gh"] += 1
    assert min(tally["offdiag"],tally["nonintegral"]) > 0
    assert tally["valid_offdiag"]>=2*len(fixtures)
    return dict(tally)


def e(x):
    return cexp(2j*pi*float(x))


def check_poisson():
    # An asymmetric Gaussian (Schwartz) tests the sign in the Fourier
    # transform. The lattice identities themselves use exact integers.
    tally = Counter()
    for _ in range(5000):
        M = rng.randrange(3,10)
        m1,m2 = rng.sample(range(M,2*M+1),2)
        d1,d2 = rng.randrange(2,31),rng.randrange(2,31)
        N = 2*rng.randrange(20,500)
        A,B = m2*d1,m1*d2
        if gcd(A,B)>1 or gcd(m1*m2,N)>1:
            continue
        D = N*(m1-m2)
        r = D*pow(A,-1,B)%B
        for j in range(-3,4):
            s = r-j*B
            t = (A*s-D)//B
            assert A*s-B*t == D
            assert (N+d1*s)%m1==0
            v = (N+d1*s)//m1
            assert N+d2*t == m2*v
            assert F(M*(N-m1*v),m1*d1*d2)==M*(j-F(r,B))
            assert (v-pow(m1,-1,d1)*N)%d1==0
            assert (v-pow(m2,-1,d2)*N)%d2==0
            tally["lattice"] += 1
        if tally["Gaussian"] < 150:
            lhs = sum(exp(-pi*(h/M-.25)**2)*e(.3*h/M+((r*h)%B)/B)
                      for h in range(-8*M,8*M+1))
            rhs = 0j
            v0 = (N+d1*r)//m1
            for j in range(-7,8):
                v = v0-j*d1*d2
                x = M*(N-m1*v)/(m1*d1*d2)-.3
                rhs += M*exp(-pi*x*x)*e(-.25*x)
            assert abs(lhs-rhs) < 2e-10
            tally["Gaussian"] += 1
    return dict(tally)

def check_line_weights():
    tally = Counter()
    for _ in range(180):
        m1,m2 = rng.sample(range(3,14),2)
        N = 2*rng.randrange(20,400)
        D = N*(m1-m2)
        if gcd(N,m1*m2)>1:
            continue
        prime_list = [p for p in (2,3,5,7,11,13,17,19,23)
                      if D*m1*m2 % p][:5]
        z = {p:F(p+1,p+3) for p in prime_list}
        h = {p:z[p]/(1+(z[p]+1/z[p]-2)/p) for p in z}
        CP = prod((1+(u+1/u-2)/p for p,u in z.items()),start=F(1))

        def hval(n):
            return prod((h[p] for p in h if n%p==0),start=F(1))

        def Jval(n):
            return prod((F(p)/h.get(p,1)-1 for p in divs(n) if base[p]==p),
                        start=F(1))

        def lv(n,Z):
            return prod((Z[p] for p in Z if n%p==0),start=F(1))

        # Compute the independent-prime expansions as rational numbers.
        inv_z = {p:1/u for p,u in z.items()}
        def terms(Z):
            d = {1:F(1)}
            for p,u in Z.items():
                d.update({n*p:v*(u-1) for n,v in d.items()})
            return d
        lam,gam = terms(z),terms(inv_z)
        I = [d for d in range(3,27) if mu[d] and gcd(d,m1)==1]
        support = [d for d in divs(abs(D)) if d<=12 and mu[d] and gcd(d,m1)==1]
        l = rng.choice(support)
        es = [d for d in I if d%l==0]
        for p in z:
            ares,bres = N*pow(m1,-1,p)%p,N*pow(m2,-1,p)%p
            assert ares != bres
            assert sum((z[p]**(int(v==ares)-int(v==bres))
                        for v in range(p)),F())/p == 1+(z[p]+1/z[p]-2)/p
            tally["local"] += 1
        lhs = rhs1 = rhs2 = F()
        for v in range(-20,41):
            a,b = m1*v-N,m2*v-N
            assert m2*a-m1*b==D
            R1 = lv(a,z)*lv(b,inv_z)
            R2 = lv(a,inv_z)*lv(b,z)
            assert R1*R2==1
            assert R1==sum(lam[r] for r in lam if a%r==0)*sum(
                gam[s] for s in gam if b%s==0)
            F1 = sum(mu[d] for d in es if a%d==0)
            F2 = sum(mu[d] for d in range(3,27) if d%l==0 and b%d==0)
            lhs += abs(F1*F2)
            rhs1 += F1**2*R1
            rhs2 += F2**2*R2
            tally["expanded_R1"] += 1
        assert lhs**2 <= rhs1*rhs2
        tally["J4"] += 1
        form = F()
        for d,f in product(es,es):
            ef = lcm(d,f)
            # J5's finite Euler factor after the common 1/lcm(d,f).
            if tally["J5"]<1500 and rng.random()<.2:
                value = sum((lam[r]*gam[s]*F(gcd(r,ef),r*s)
                             for r in lam for s in gam if gcd(r,s)==1 and gcd(s,ef)==1),F())
                # The only exclusions are (r,s)>1 and (s,ef)>1.
                assert value == CP*hval(ef)
                tally["J5"] += 1
            g = gcd(d,f)
            assert hval(ef)/ef == (hval(d)*hval(f)/(d*f))*sum(Jval(r) for r in divs(g))
            form += mu[d]*mu[f]*hval(ef)/ef
            tally["pair"] += 1
        dec = sum((Jval(r)*sum((mu[d]*hval(d)/d for d in es if d%r==0),F())**2
                   for r in range(1,27) if mu[r]),F())
        assert form == dec and form>=0
        tally["quadratic"] += 1
    return dict(tally)


def unit_characters(n):
    # Build characters on each prime power by decomposing its unit group
    # into cyclic components. Values are stored as exact phase fractions.
    loc = []
    q = n
    while q>1:
        p = spf[q]
        pp = 1
        while q%p==0:
            q //= p
            pp *= p
        phi = pp-pp//p
        if p==2 and pp>=8:
            components = [(pp-1,2),(5,phi//2)]
        else:
            gen = next(x for x in range(1,pp) if gcd(x,pp)==1
                       and all(pow(x,h,pp)!=1 for h in divs(phi) if h!=phi))
            components = [(gen,phi)]
        orders = [a for _,a in components]
        coords = list(product(*(range(o) for o in orders)))
        logs = {prod(pow(g,v,pp) for v,(g,_) in zip(row,components))%pp:row for row in coords}
        assert len(logs)==phi
        loc.append((pp,[{x:sum(F(h*j,o) for h,j,o in zip(i,row,orders))%1
                         for x,row in logs.items()} for i in coords]))
    for tup in product(*(chars for _,chars in loc)):
        yield {x:sum((ch[x%pp] for (pp,_),ch in zip(loc,tup)),F())%1
               for x in range(n) if gcd(x,n)==1}


def check_relative_conductor():
    tally = Counter()
    for N in range(2,25,2):
        for s in range(1, min(19,100//N+1)):
            D = N*s
            v = [complex(rng.randrange(-5,6),rng.randrange(-3,4)) for _ in range(D)]
            lhs = rhs = 0.
            for ch in unit_characters(D):
                # Exact conductor by testing triviality on every reduction kernel.
                cond = next(d for d in divs(D)
                            if all(theta==0 for x,theta in ch.items() if (x-1)%d==0))
                if cond//gcd(cond,N)!=s:
                    continue
                tally["relative"] += 1
                tally["overlap"] += int(gcd(N,s)>1)
                vals = [e(ch[x]) if x in ch else 0j for x in range(D)]
                lhs += abs(sum(z*w for z,w in zip(v,vals)))**2/len(ch)
                for a in range(N):
                    for b in range(s):
                        if gcd(b,s)==1:
                            continue
                        c = sum(vals[a+N*j]*e((-b*j%s)/s) for j in range(s))
                        assert abs(c)<2e-10
                        tally["vanishing"] += 1
            for a in range(N):
                for b in range(s):
                    if gcd(b,s)==1:
                        rhs += abs(sum(v[a+N*j]*e((-b*j%s)/s) for j in range(s)))**2/s
            assert lhs <= rhs+1e-8
            tally["Bessel"] += 1
    return dict(tally)


if __name__ == "__main__":
    assert __debug__, "Do not use -O; these checks rely on assertions"
    for test in (check_reflection, check_energy, check_poisson,
                 check_line_weights, check_relative_conductor):
        print(test.__name__,test(),flush=True)
    print("OK")

