"""Finite exact regression checks for the second-round identities.
Run with D:/anaconda/python.exe -I -B F1_round2_check.py.
No data files, random seeds, network or external Python packages are used.
No claim about asymptotic cancellation follows from these tests.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd, lcm, prod
from functools import lru_cache


@lru_cache(None)
def factors(n):
    out = []
    p = 2
    while p*p <= n:
        while n % p == 0:
            out.append(p)
            n //= p
        p += 1
    if n > 1:
        out.append(n)
    return tuple(out)


def mu(n):
    f = factors(n)
    return (-1)**len(f) if len(set(f)) == len(f) else 0


def phi(n):
    r = n
    for p in set(factors(n)):
        r -= r//p
    return r


@lru_cache(None)
def divisors(n):
    return tuple(i for i in range(1, n+1) if n % i == 0)


def bc_phase():
    b7 = b8 = cross = 0
    for x in [1, 2, 8, 30, 97]:
        for p, t in product([2, 3, 5, 7, 11], repeat=2):
            if p == t:
                continue
            for r, v in product(range(1, 30), repeat=2):
                if gcd(x, r*v) > 1 or gcd(p, r) > 1 or gcd(t, v) > 1:
                    continue
                h, s1, s2, per = gcd(r, v), r//gcd(r, v), v//gcd(r, v), lcm(r, v)
                if max(r, v) <= 12:
                    fr, fv = phi(r), phi(v)
                    ac = sum(((fr if (z*p-x) % r == 0 else 0) - (gcd(z, r) == 1)) *
                             ((fv if (z*t-x) % v == 0 else 0) - (gcd(z, v) == 1))
                             for z in range(per))
                    assert ac * phi(h) == fr*fv*(phi(h)*int((p-t) % h == 0) - 1)
                    b7 += 1
                if (p-t) % h:
                    continue
                w = (x*((p-t)//h)*pow(t*s1, -1, p*s2)) % (p*s2)
                z, rem = divmod(x+h*s1*w, p)
                assert not rem and (t*z-x) % v == (p*z-x) % r == 0
                rhs = Fraction(x, p*per) + Fraction(x*((p-t)//h)*pow(t*s1, -1, p*s2), p*s2)
                assert (rhs - Fraction(z, per)).denominator == 1
                cross += int(v % p == 0 or r % t == 0)
                b8 += 1
    return b7, b8, cross


def marked():
    bands = ((3, 5), (7, 11, 13), (17, 19))
    occ = lambda v, i: sum(v % p == 0 for p in bands[i])
    chosen = rec = 0
    for n in range(1, 1601):
        for mask in range(1 << len(bands)):
            allowed = sorted(p for i in range(len(bands)) if mask & (1 << i) for p in bands[i])
            t = sum(mu(n//a) for a in divisors(n) if all(p in allowed for p in factors(a)))
            assert t == mu(n) * all(n % p for p in allowed)
            t = -sum(mu(n//p) for p in allowed if n % p == 0 and
                     all((n//p) % v for v in allowed if v <= p))
            assert t == mu(n) * any(n % p == 0 for p in allowed)
            rec += 1
        if mu(n) == 0:
            continue
        for K in range(1, 4):
            val = Fraction()
            for inds in combinations(range(3), K):
                for ps in product(*(bands[i] for i in inds)):
                    a = prod(ps)
                    if n % a:
                        continue
                    v = n//a
                    if any(occ(v, i) for i in range(max(inds)) if i not in inds):
                        continue
                    val += Fraction((-1)**K*mu(v), prod(1 + occ(v, i) for i in inds))
            assert val == mu(n)*int(sum(occ(n, i) > 0 for i in range(3)) >= K)
            chosen += 1
    return rec, chosen


def even_projection():
    # Substitute an arbitrary additive length for log (distinct prime weights);
    # use doubled x = 2*length(d)-length(n) and an exact even profile.
    length = lambda n: sum(p*p + 3 for p in factors(n))
    profile = lambda x: abs(x) if abs(x) > 50 else x*x % 23
    ep = {}
    for n in range(1, 1301):
        A = E = 0
        for d in divisors(n):
            x = 2*length(d) - length(n)
            E += mu(n)**2*mu(d)*profile(x)
            A += mu(n)**2*mu(d)*(profile(x)-x)
        P = length(n) if len(factors(n)) == 1 else 0
        assert A == E + 2*P
        if len(factors(n)) % 2 or not mu(n):
            assert not E
        ep[n] = (A, E, P)
    for N in range(4, 1301, 2):
        AA = AP = EE = PP = 0
        for n in range(1, N):
            if gcd(n, N) != 1:
                continue
            a, e, p = ep[n]
            b, f, q = ep[N-n]
            AA += a*b
            AP += a*q
            EE += e*f
            PP += p*q
        assert EE == AA - 4*AP + 4*PP
    return len(ep), len(range(4, 1301, 2))


def determinant():
    # Check (12) congruence parametrization including shared factors S0
    # with the arithmetic modulus u. All residue assertions are exact.
    tests = shared = 0
    for S in (1, 2, 3, 6, 10, 15):
        for H in (1, 7, 11, 16, 23):
            if gcd(H, S) > 1:
                continue
            for u in range(1, 31):
                S0 = gcd(S, u)
                S1 = S//S0
                for y in range(S):
                    if gcd(y, S0) != 1:
                        continue
                    for z in range(S):
                        for t in range(S):
                            if (u*t-y*z-H) % S:
                                continue
                            images = set()
                            for w in range(u):
                                W = y+S*w
                                if gcd(W, u) > 1:
                                    continue
                                V = u*S0
                                r = pow(W, -1, V)
                                n = (((u*t-H-y*z)//S-z*w)*r) % u
                                assert (S*n+z-(u*t-H)*r) % V == 0
                                assert ((W-y)*pow(S1, -1, V)-S0*w) % V == 0
                                images.add(W % V)
                                tests += 1
                                shared += int(S0 > 1)
                            assert len(images)*phi(S0) == phi(u)*S0
    return tests, shared


def local_densities():
    # M6 and Z3 are identities of local densities before sieve truncation.
    ct = 0
    for p in (2, 3, 5, 7, 11):
        for N in range(1, 30):
            if N % p == 0:
                continue
            for k in range(1, 22):
                if k % p == 0 or gcd(k, N) > 1:
                    continue
                a = Counter()
                for d in range(p*k):
                    if gcd(d, k) != 1:
                        continue
                    r = (N*pow(d, -1, k)) % k
                    for s in range(r, p*k, k):
                        q = (N-d*s)//k
                        a['d'] += d % p == 0
                        a['s'] += s % p == 0
                        a['ds'] += int(d % p == s % p == 0)
                        a['q'] += q % p == 0
                        assert q % p or (s % p and d % p)
                assert a['d'] == a['s'] == p*phi(k)
                assert a['ds'] == phi(k)
                assert a['q'] == (p-1)*phi(k)
                ct += 1
    return ct


if __name__ == "__main__":
    print("B7, B8, crossed divisibility", bc_phase())
    print("R3 / B10 and mark weights", marked())
    print("E2 point and bilinear identities", even_projection())
    print("root classes, including shared prime factors", determinant())
    print("local sieve probabilities", local_densities())

