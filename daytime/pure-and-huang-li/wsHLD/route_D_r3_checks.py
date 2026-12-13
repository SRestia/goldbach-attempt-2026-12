"""Finite identity tests for route_D_r3.md. Pure stdlib, no file I/O.

Small M has M**.96 >= P/2. The small partial band uses M/8.
Pass --natural for an additional fixed even N using the original exponent.
These tests do not infer any asymptotic cancellation.
"""
from cmath import exp
from functools import lru_cache
from math import ceil, gcd, isqrt, log, pi, sqrt

errors = {}
counts = {}


def check(tag, lhs, rhs, tol=1.e-8):
    err = abs(lhs - rhs)
    errors[tag] = max(errors.get(tag, 0), err)
    counts[tag] = counts.get(tag, 0) + 1
    if err > tol:
        raise AssertionError((tag, lhs, rhs, err))


@lru_cache(None)
def arithmetic(k):
    """mu, Lambda for positive integer k."""
    if k == 1:
        return 1, 0.
    factors, mu = [], 1
    u = k
    for p in range(2, isqrt(k) + 1):
        if u % p:
            continue
        factors.append(p)
        u //= p
        mu *= -1
        while u % p == 0:
            u //= p
            mu = 0
    if u > 1:
        factors.append(u)
        mu *= -1
    return mu, (log(factors[0]) if len(factors) == 1 else 0.)


def mu(x):
    return arithmetic(x)[0]


def lam(x):
    return arithmetic(x)[1]


def roots(m):
    return [exp(2j*pi*k/m) for k in range(m)]


def balanced(P):
    return range(-((P-1)//2), P//2+1)


def window(t):
    # Exact plateau sufficient here. No derivatives enter the finite identities.
    return max(0., min(1., (t-.41)/.039, (.69-t)/.105))


def test_balanced(N):
    M = sqrt(N)
    P = ceil(M)
    I = range(ceil(.75*M), int(.8*M)+1)
    u = {d: mu(d) for d in I if gcd(d, N) == 1 and mu(d)}
    v = {l: lam(l) for l in I if gcd(l, N) == 1 and lam(l)}
    mods = [q for q in u]
    msum, hits = 0., 0
    for q in mods:
        H = q*P
        rot = roots(H)
        def root(i):
            return rot[i % H]
        # Use exact integer phase numerators with denominator qP.
        m = {k: mu(k)*window(k/M) for k in range(1, P+1) if gcd(k, q*N) == 1}
        products = [(d, l, u[d]*v[l]) for d in u for l in v]
        sols = [(d, l, c, (N-d*l)//q) for d, l, c in products if (N-d*l) % q == 0]
        target = sum(c*m.get(k, 0) for d, l, c, k in sols)
        hits += sum(int(bool(m.get(k, 0))) for _, _, _, k in sols)
        msum += abs(target)
        A = {a: sum(c*root(-a*k*q) for k, c in m.items()) for a in balanced(P)}
        check("DFT-A", sum(abs(z)**2 for z in A.values())/P, sum(c*c for c in m.values()))
        dup = {(b*P+a) % H for b in range(q) for a in balanced(P)}
        check("grid", len(dup), H)
        for name, band in [("full", list(A)), ("partial", [a for a in A if abs(a) > M/8])]:
            orig, reord, direct = 0j, 0j, 0j
            for a in band:
                raw = sum(c*root((r*(N*pow(d, -1, q)-l))*P+a*(N-d*l))
                          for d, l, c in products if gcd(q, d) == 1 for r in range(q))
                changed = sum(c*root((b*P+a)*(N-d*l))
                              for b in range(q) for d, l, c in products)
                direct_a = sum(c*root(a*q*k) for d, l, c, k in sols)
                check("40-"+name, raw/q, changed/q)
                check("37-"+name, raw/q, direct_a)
                orig += A[a]*raw/H
                reord += A[a]*changed/H
                direct += A[a]*direct_a/P
            check("41-"+name, orig, reord)
            check("38-"+name, orig, direct)
            if name == "full":
                check("diophantine", orig, target)
            Wsum = 0j
            for d in u:
                if gcd(d, q) > 1:
                    continue
                terms = {l: v[l]*sum(A[a]*root(a*(N-d*l)) for a in band)/P for l in v}
                Wsq = 0.
                for j in range(1, q+1):
                    r = (j*pow(N, -1, q)) % q
                    W = u[d]*sum(z*root(-r*l*P) for l, z in terms.items())/q
                    Wsum += W*root(j*pow(d, -1, q)*P)
                    Wsq += abs(W)**2
                    check("39", r*N*(d*pow(d, -1, q)+q*pow(q, -1, d)-1) % (d*q), 0)
                check("63-"+name, Wsq, sum(abs(z)**2 for z in terms.values())/q)
            check("62-"+name, Wsum, orig)
            # Reorder with (d,q)=1 retained. These terms implement (120).
            pairs, R = [], []
            for d in u:
                if gcd(d, q) != 1:
                    continue
                row = 0j
                for l in v:
                    phase = (N-d*l) % q
                    amp = u[d]*v[l]*sum(A[a]*root(a*(N-d*l)) for a in band)/P
                    pairs.append((phase, amp))
                    if phase == 0:
                        row += amp
                R.append(row)
            B = [sum(z*root(b*phase*P) for phase, z in pairs)/q for b in range(q)]
            check("116-signed-"+name, sum(R), orig)
            if name == "full":
                check("117-positive", sum(map(abs, R)), sum(abs(c*m.get(k, 0)) for d, l, c, k in sols))
            check("120-sum-"+name, sum(B), orig)
            corr = [sum(B[(b+h) % q]*B[b].conjugate() for b in range(q)) for h in range(q)]
            check("120-energy-"+name, sum(corr), abs(orig)**2)
            # Orthogonality in the b difference, with a window wrapping around 0.
            for h in {0, 1, q-1, q//2}:
                kern = sum(x*y.conjugate()*root(h*t*P) for t, x in pairs
                           for z, y in pairs if t == z)/q
                check("121-kernel-"+name, corr[h], kern)
            for d, l, c, k in sols:
                if name != "full" or not lam(l) or l == 1:
                    continue
                if any(l % i == 0 for i in range(2, isqrt(l)+1)):
                    continue
                # e|q,k; f|N,d; h^2|d; j^2|k in (133), with no truncation.
                total = 0
                for e in divisors(q):
                    for f in divisors(gcd(N, d)):
                        for h in divisors(d//f):
                            if d % (f*h*h) or gcd(h, q*N) != 1:
                                continue
                            for j in range(1, isqrt(k)+1):
                                if gcd(j, h*q*N*l) != 1:
                                    continue
                                Q = q*e*j*j
                                if gcd(f*h*h*l, Q) != 1:
                                    continue
                                res = N*pow(f*h*h*l, -1, Q) % Q
                                if d//(f*h*h) % Q == res:
                                    total += mu(e)*mu(f)*mu(h)*mu(j)
                check("133-CRT", total, mu(k)**2*int(gcd(k, q*N) == 1))
    return len(mods), hits, msum


def test_cutoffs(N, K):
    P = 4*K
    for q in range(1, 22):
        if gcd(q, N) != 1 or not mu(q):
            continue
        H, y = q*P, N-1-((29*q + K) % N)
        R = roots(H)
        m = {k: mu(k) for k in range(K//2+1, 3*K) if gcd(k, q*N) == 1}
        A = {a: sum(c*R[(-a*k*q) % H] for k, c in m.items()) for a in balanced(P)}
        # Deliberately use a generic, real, signed c(n). The identity is coefficientwise.
        inds = {n: (n % 7)-3 for n in range(1, y+1) if q*K <= N-n < 2*q*K}
        for name, band in [("full", list(A)), ("partial", [a for a in A if abs(a) > K/4])]:
            grid = sum(A[a]*sum(c*R[((b*P+a)*(N-n)) % H] for n, c in inds.items())
                       for b in range(q) for a in band)/H
            direct = sum(A[a]*sum(c*R[(a*(N-n)) % H] for n, c in inds.items() if (N-n) % q == 0)
                         for a in band)/P
            check("75-"+name, grid, direct)
            if name == "full":
                check("75-sharp-cut", grid,
                      sum(c*m.get((N-n)//q, 0) for n, c in inds.items() if (N-n) % q == 0))


@lru_cache(None)
def units(D):
    return tuple(t for t in range(D) if gcd(t, D) == 1)


@lru_cache(None)
def kl(D):
    R = roots(D)
    return [sum(R[(a+z*pow(a, -1, D)) % D] for a in units(D))/sqrt(D)
            for z in range(D)]


def test_complete():
    for N in range(2, 101, 2):
        divs = [d for d in range(1, N+1) if not N % d]
        for x in units(N)[:3]:
            for y in sorted(set(units(N)[:5]) | {N-x}):
                total = 0j
                for D in divs:
                    K = kl(D)
                    corr = [K[(t*x) % D]*K[(-t*y) % D].conjugate() for t in range(D)]
                    ram = sum(d*mu(D//d) for d in divs if D % d == 0 and (x+y) % d == 0)
                    check("82-Ramanujan", sum(corr), ram)
                    w = sum(mu(r)**2/r for r in divs if N % (D*r) == 0 and gcd(D, r) == 1)
                    total += w*sum(corr[t] for t in units(D))
                check("82-units", total/N, int((x+y) % N == 0))
        for p in (3, 5, 7):
            if N % p == 0:
                continue
            A = (p*p*pow(p, -1, N)*p + 2*N*N*pow(N, -1, p)*N) % (N*p)
            for h in (1, 2, p, p+1, 2*p, N+1):
                check("83-CRT", kl(N*p)[(A*h) % (N*p)], kl(N)[h % N]*kl(p)[2*h % p])
            check("83-auxiliary", sum(abs(kl(p)[a])**2 for a in units(p)), p-1-1/p)



def divisors(n):
    return [a for a in range(1, n+1) if n % a == 0]


def test_arithmetic():
    # Auxiliary toy thresholds only; never used to claim any cancellation.
    U = 3
    band = (5, 7, 11)
    def marked(n):
        return any(n % p == 0 for p in band)
    for n in range(U+1, 1001):
        divs = divisors(n)
        pair = [(u, v) for u in divs for v in divs if n % (u*v) == 0]
        m1 = -sum(mu(u)*mu(v) for u, v in pair if max(u, v) <= U)
        m2 = sum(mu(u)*mu(v) for u, v in pair if min(u, v) > U)
        l1 = (sum(mu(u)*log(n//u) for u in divs if u <= U)
              - sum(mu(u)*lam(v) for u, v in pair if max(u, v) <= U))
        l2 = sum(mu(u)*lam(v) for u, v in pair if min(u, v) > U)
        check("100-mu", m1+m2, mu(n))
        check("100-Lambda", l1+l2, lam(n))
        if all(n % (p*p) for p in band):
            repeat = -sum(mu(n//p)/(1+sum(not ((n//p) % l) for l in band))
                          for p in band if not n % p)
            check("100-mark", repeat, mu(n)*marked(n))
        for gd in (0, 1):
            gk = int(marked(n))
            hard = m2*l2*gk + m2*lam(n)*(1-gk) + m1*lam(n)*(1-gd)
            removed = mu(n)*l1*gk + m1*lam(n)*gd - m1*l1*gk
            check("101-algebra", hard+removed, mu(n)*lam(n))

    failures_without_f = 0
    for N in range(100, 503, 2):
        for q in (3, 5, 7, 11):
            for d in (5, 7, 9, 13):
                for ar, rp in ((1, 1), (3, 1), (5, 3), (7, 5)):
                    if gcd(q*ar*d*rp, N) > 1 or gcd(q, ar) > 1:
                        continue
                    # q ar v + d rp j = N, retain (v,qN)=(j,N)=1.
                    bound = (N-1)//(d*rp)
                    exact = 0
                    for j in range(1, bound+1):
                        v, rem = divmod(N-d*rp*j, q*ar)
                        if rem == 0 and gcd(v, q*N) == gcd(j, N) == 1:
                            exact += 1
                    extended, without_f = 0, 0
                    for e in divisors(q):
                        for f in divisors(N):
                            if not mu(e)*mu(f):
                                continue
                            h1, h2 = q*ar*e, d*rp*f
                            if gcd(h1, h2) > 1:
                                continue
                            residue = N*pow(h2, -1, h1) % h1
                            first = residue or h1
                            number = max(0, 1+(bound//f-first)//h1)
                            term = mu(e)*mu(f)*number
                            extended += term
                            if f == 1:
                                without_f += term
                    failures_without_f += int(exact != without_f)
                    check("107-coprimality", exact, extended)
    assert failures_without_f
    print(f"Toy cross term: omitting f would give {failures_without_f} mismatches.")



def test_fixed_modulus():
    """Equation (133) before the analytic truncations, fixed N only."""
    N = 2**24
    M = isqrt(N)
    low, high = 3*M//4, 4*M//5
    primes = [p for p in range(low, high+1)
              if all(p % a for a in range(2, isqrt(p)+1))]
    cases = 0
    for q in range(low, high+1):
        if not mu(q) or gcd(q, N) > 1:
            continue
        for p in primes:
            if gcd(p, q*N) != 1:
                continue
            r = N*pow(p, -1, q) % q
            d = low+(r-low) % q
            if d > high:
                continue
            k = (N-d*p)//q
            exact = mu(q*k)**2*mu(d)**2*int(gcd(q*k, N) == 1)
            chk = 0
            for e in divisors(gcd(q, k)):
                for f in divisors(gcd(d, N)):
                    if mu(e)*mu(f) == 0:
                        continue
                    for h in range(1, isqrt(d//f)+1):
                        if d % (f*h*h) or gcd(h, q*N) > 1 or not mu(h):
                            continue
                        for j in range(1, isqrt(k//e)+1):
                            if gcd(j, h*q*N) > 1 or not mu(j):
                                continue
                            R = q*e*j*j
                            val = int(d//(f*h*h) % R == N*pow(f*h*h*p, -1, R) % R)
                            chk += mu(h)*mu(j)*mu(e)*mu(f)*val
            check("133-sieve-before-trunc", chk, exact)
            cases += 1
    assert cases > 20


def test_inverse_frequencies():
    for m in range(3, 100):
        if mu(m) == 0:
            continue
        inv = {x: pow(x, -1, m) for x in units(m)}
        sample = [u for u in range(max(1, isqrt(m)//2), 2*isqrt(m)+1) if gcd(u, m) == 1]
        multiplicities = [0]*m
        R = roots(m)
        for u in sample:
            for v in sample:
                multiplicities[(inv[u % m]+inv[v % m]) % m] += 1
        check("127-energy-identity", sum(abs(sum(R[(a*inv[u % m]) % m] for u in sample))**4
                                        for a in range(m))/m, sum(x*x for x in multiplicities))
        two_omega = sum(abs(mu(b)) for b in divisors(m))
        for h in range(1, m):
            counts = [0]*m
            for v in inv:
                if (v+h) % m in inv:
                    counts[(inv[v]-inv[(v+h) % m]) % m] += 1
            check("130-fiber-bound", int(max(counts) <= gcd(h, m)*two_omega), 1)
        # Check exact h regrouping with a real linear phase and complex coefficients.
        theta = sqrt(2)/3
        vset = [v for v in inv if v <= (2*m)//3]
        ans = 0.
        for u in sample:
            z = sum(mu(v)*v**(2.5j)*R[inv[u % m]*inv[v] % m]*exp(2j*pi*theta*u*v)
                    for v in vset)
            ans += abs(z)**2
        bb = 0j
        for v in vset:
            for w in vset:
                h = w-v
                bb += mu(v)*mu(w)*(v/w)**(2.5j)*sum(
                    exp(-2j*pi*theta*h*u)*R[((inv[v]-inv[w])*inv[u % m]) % m] for u in sample)
        check("130-difference", ans, bb)



def test_exponents_and_factors():
    from fractions import Fraction as F
    # Entries in section 24. Numerical inequalities here are rational arithmetic.
    for t_zero, theta_zero, den in [(False, True, 30), (True, False, 34), (False, False, 54)]:
        rho = F(1, den)
        alpha = (4 if theta_zero else 8)*rho
        b = 2*rho
        c = (1 if theta_zero else F(1, 2))-2*rho
        if t_zero:
            terms = [F(1, 2)+2*alpha, 1-c/2]
        else:
            terms = [1-b/2, F(3, 4)+b/4+3*alpha/2, 1+b/4+alpha/2-c/4]
        if theta_zero:
            assert 1-alpha < c
            terms += [F(1, 2)+c/2, 1-alpha/4]
        else:
            assert 1-alpha < 1-4*rho and c > 4*rho
            terms += [F(3, 4)+c/2, 1-alpha/8, 1-c/4, 1-alpha/2]
        check("134-exponents", max(terms), 1-rho)
    # For p not dividing N, x=qk modulo p^2 should avoid p^2 | x and p^2 | (N-x).
    # Conditional on the prime variable being a p-adic unit, the two forbidden
    # products are disjoint. Pairs are counted modulo p^2, with N normalized to 1.
    for p in [3, 5, 7, 11, 13, 17, 19, 23]:
        z = p*p
        good = [sum((q*k) % z not in (0, 1) for k in range(z)) for q in range(z)]
        check("141-local-density", F(sum(good), z**2), 1-F(4, p**2)+F(3, p**3))
        # In the square the two k variables share q.
        check("142-local-density", F(sum(g*g for g in good), z**3),
              (1-F(1,p))*((1-F(2,p**2))**2+F(1,p)*(1-F(1,p))**2))


def test_original_cut():
    """One fixed N, one admissible prime q. Check the unmodified M**0.96 band."""
    import math
    M = (1 << 25) + 64
    N = M*M
    lo, hi = (3*M+3)//4, 4*M//5
    # A byte per entry for primes; a second byte array codes +1, -1, 0.
    prime = bytearray(b'\x01')*(hi+1)
    prime[:2] = b'\x00\x00'
    for p in range(2, isqrt(hi)+1):
        if prime[p]:
            prime[p*p::p] = b'\x00'*((hi-p*p)//p+1)
    sign = bytearray(hi+1)
    flip = bytes.maketrans(b'\x00\x01', b'\x01\x00')
    extra = {}
    p = prime.find(b'\x01', 2)
    while p != -1:
        sign[p::p] = sign[p::p].translate(flip)
        if p*p <= hi:
            sign[p*p::p*p] = b'\x02'*(hi//(p*p))
            v = p*p
            while v <= hi:
                if v >= lo:
                    extra[v] = log(p)
                v *= p
        p = prime.find(b'\x01', p+1)
    q = prime.find(b'\x01', 31*M//40)
    assert lo < q < hi and gcd(q, N) == 1
    codes = (1, -1, 0)
    # Independently check the segmented signs against trial division at sparse points.
    for k in range(lo, hi, 13747):
        check("original-mu", codes[sign[k]], mu(k))
    for p in range(2, isqrt(M)+1):
        if prime[p] and M % p == 0:
            sign[p::p] = b'\x02'*(hi//p)
    # The remaining prime divisors of M must also be masked.
    z = M
    for p in range(2, isqrt(M)+1):
        while z % p == 0:
            z //= p
    if z > 1:
        sign[z::z] = b'\x02'*(hi//z)

    def transition(x):
        if x <= 0:
            return 0.
        if x >= 1:
            return 1.
        a, b = math.exp(-1/x), math.exp(-1/(1-x))
        return a/(a+b)

    # |a|>M**.96 iff |a|**25 > M**24. Avoid any rounding at a cutoff.
    high = []
    a = M//2
    while a**25 > M**24:
        high.append(a)
        if a*2 != M:
            high.append(-a)
        a -= 1
    assert high == [M//2, M//2-1, 1-M//2]
    A0, A1 = 0., 0j
    freq = 2j*pi/M
    for k in range(int(.410*M), int(.690*M)+1):
        if sign[k] == 2:
            continue
        # Nonzero k is odd, k<q, so e(-k/2)=-1.
        x = k/M
        w = transition((x-.410)/.039)*transition((.690-x)/.105)
        m = -codes[sign[k]]*w
        A0 += m
        A1 += m*exp(freq*k)
    A = [A0, A1, A1.conjugate()]
    # First order of enumeration: start with primes and their powers.
    solutions = []
    for l in range(lo, hi+1):
        if not prime[l] and l not in extra:
            continue
        if gcd(l, q*N) != 1:
            continue
        d = lo+(N*pow(l, -1, q)-lo) % q
        if d > hi or sign[d] == 2:
            continue
        k, rem = divmod(N-d*l, q)
        assert rem == 0 and k % 2 == 1 and 0 < k < q
        val = codes[sign[d]]*(log(l) if prime[l] else extra[l])
        solutions.append((d*l, d, l, k, val))
    solutions.sort()
    # Second order: start with d and take the inverse modulo q.
    rows = {}
    for d in range(lo, hi+1):
        if d == q or sign[d] == 2:
            continue
        l = lo+(N*pow(d, -1, q)-lo) % q
        if l > hi or gcd(l, N) != 1 or (not prime[l] and l not in extra):
            continue
        k = (N-d*l)//q
        val = codes[sign[d]]*(log(l) if prime[l] else extra[l])
        # Reconstruct the projection by its independent, three-term trig form.
        U = -(A0+2*(A1*exp(-freq*k)).real)/M
        rows[(d, l)] = val*U
    assert solutions and set(rows) == {(d, l) for _, d, l, _, _ in solutions}
    B = [0j, 0j, 0j]
    full, absolute, direct, hi_sum, peak = 0., 0., 0., 0., 0.
    endpoints = 0
    for idx, (n, d, l, k, val) in enumerate(solutions):
        full += val*codes[sign[k]]
        absolute += abs(val*codes[sign[k]])
        for i, a in enumerate(high):
            B[i] += val*exp(freq*((a*k) % M))
        hi_sum = sum(x*y for x, y in zip(A, B))/M
        direct += rows[(d, l)]
        check("original-high-prefix", direct, hi_sum, 1.e-9)
        # All factorizations of the same n must enter a moving cutoff together.
        if idx+1 == len(solutions) or solutions[idx+1][0] != n:
            endpoints += 1
            peak = max(peak, abs(hi_sum))
            check("original-high-all-y", direct, hi_sum, 1.e-9)
    print(f"Natural cutoff: N={N}, q={q}, M=P={M}, high={high}, support={len(rows)}")
    print(f"endpoints={endpoints}  full={full:.12g}  abs={absolute:.12g}  high={hi_sum.real:.12g}  max_y={peak:.12g}")



if __name__ == "__main__":
    import sys
    if '--natural' in sys.argv:
        test_original_cut()
    test_exponents_and_factors()
    test_arithmetic()
    test_fixed_modulus()
    test_inverse_frequencies()
    hits = 0
    for N in (10000, 12544, 14018, 16384, 17438, 21086, 27676, 30626, 33284, 40292):
        nmods, nhits, magnitude = test_balanced(N)
        hits += nhits
        print(f"N={N:5d}  moduli={nmods:2d}  supported solutions={nhits:2d}  abs-total={magnitude:.6g}")
    assert hits >= 10
    for k0 in (4, 8, 16):
        test_cutoffs(376, k0)
    test_complete()
    for key in sorted(errors):
        print(f"{key:24s}  n={counts[key]:7d}  max abs err={errors[key]:.3g}")
    print(f"PASS: {sum(counts.values())} individual checks. These are finite identities only.")
