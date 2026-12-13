"""Finite identities from 20A and 20B. All the tests use integers or fractions."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt, lcm, prod
from random import Random


def prime(n):
    return n >= 2 and all(n % p for p in range(2, isqrt(n) + 1))


def phase_checks():
    rng = Random(20261213)
    cases = 0
    for B in range(2, 8):
        A = [[rng.randrange(-5, 6) + 1j*rng.randrange(-6, 6)
              for _ in range(B)] for _ in range(5)]

        def sq(z):
            return int(z.real**2 + z.imag**2)

        D = sum(sq(x) for row in A for x in row)
        K = sum(sq(sum(row)) for row in A)
        buckets = defaultdict(lambda: [0, 0])
        moments = [0]*4
        for z in product((1, -1, 1j, -1j), repeat=B):
            t = sq(sum(z))
            V = sum(sq(sum(a*b for a, b in zip(row, z))) for row in A)
            buckets[t][0] += 1
            buckets[t][1] += V
            for j in range(4):
                moments[j] += t**j
            cases += 1
        for t, (mass, val) in buckets.items():
            assert B*(B-1)*val == mass*(B*(B-1)*D + (K-D)*(t-B))
        assert moments == [4**B*f for f in
                           (1, B, 2*B**2-B, 6*B**3-9*B**2+4*B)]
        assert sum((t-B)*v for t, (_, v) in buckets.items()) == 4**B*(K-D)
    print("Z2 conditional identity and moments up to order 3:", cases)


def sieve_checks(N, Y, D):
    primes = [p for p in range(2, D+1) if prime(p) and N % p]
    sf = [(prod(p for p, e in zip(primes, v) if e),
           tuple(p for p, e in zip(primes, v) if e))
          for v in product((0, 1), repeat=len(primes))]
    sf = [(r, v) for r, v in sf if r <= D]
    G = sum(Q(1, prod(p-1 for p in v)) for _, v in sf)
    coeff = defaultdict(Q)
    for r, v in sf:
        for b in product((0, 1), repeat=len(v)):
            j = prod(p for p, e in zip(v, b) if e)
            coeff[j] += Q((-1)**sum(b)*j, prod(p-1 for p in v))/G
    lam = defaultdict(Q)
    for d, x in coeff.items():
        for e, y in coeff.items():
            lam[lcm(d, e)] += x*y

    def weight(h):
        return (sum(prod(Q(1-p*(not h % p), p-1) for p in v)
                    for r, v in sf)/G)**2

    assert sum(c/d for d, c in lam.items()) == 1/G
    for k in (0, 1):
        calc = sum(c/prod(p-k for p in primes if not d % p)
                   for d, c in lam.items())
        direct = Q()
        for b in product((0, 1), repeat=len(primes)):
            h = prod(p for p, e in zip(primes, b) if e)
            prob = prod(Q(1 if e else p-k-1, p-k)
                        for p, e in zip(primes, b))
            direct += prob*weight(h)
        assert direct == calc

    aa = [a for a in range(Y, 2*Y) if prime(a) and N % a]
    assert all(a > D for a in aa)
    ps = {p for p in range(2, N) if prime(p)}
    rows = set()
    main = Q()
    lhs = Q()
    mixed = Q()
    model = Q()
    diag = Q()
    cnt = 0
    V = {p: (p % 7)+1 for p in ps}
    for h in range(1, (N-1)//Y+1):
        if gcd(h, N) != 1:
            continue
        cnt += 1
        w = weight(h)
        assert w == sum(c for d, c in lam.items() if not h % d)
        if all(h % p for p in primes):
            assert w == 1
        A = [(a, N-a*h) for a in aa if N-a*h in ps]
        R = sum(V[p] for _, p in A)
        B = sum(a*h < N for a in aa)
        lhs += w*(R-B)**2
        model += w*B**2
        mixed += w*R*B
        diag += w*sum(V[p]**2 for a, p in A)
        for a, p in A:
            for b, q in A:
                if a == b:
                    continue
                rows.add((a, b, p, q))
                main += w*V[p]*V[q]
    assert lhs == main+diag-2*mixed+model
    equations = set()
    for a in aa:
        for b in aa:
            if a == b:
                continue
            for p in ps:
                q, r = divmod(b*p-N*(b-a), a)
                if r or q not in ps:
                    continue
                h, r = divmod(N-p, a)
                assert r == 0 and N-q == b*h
                if gcd(h, N) == 1:
                    equations.add((a, b, p, q))
    assert rows == equations
    print(f"N={N} Y={Y} D={D} G={G} sieve rows={cnt} prime quadruples={len(rows)}")


if __name__ == "__main__":
    phase_checks()
    for params in ((700, 8, 7), (1810, 16, 13), (3994, 16, 15),
                   (7106, 32, 19), (12582, 32, 23), (20474, 64, 23)):
        sieve_checks(*params)
