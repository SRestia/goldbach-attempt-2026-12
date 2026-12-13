"""Finite checks for CHLF1A. Standard library, no file or network I/O."""
from math import gcd, isqrt, log, fsum
from time import perf_counter


def lattice_checks():
    roots = pairs = 0
    for n in (2, 4, 6, 8, 12, 18, 24, 30, 36, 60, 72, 120):
        # Each column Hermite basis ((a,0),(b,d)) represents one lattice.
        bases = [(a, b, n // a) for a in range(1, n+1)
                 if n % a == 0 for b in range(a)]
        ordinary = {}
        for u in range(1, 22):
            for v in range(1, 22):
                c = gcd(u, v)
                hits = []
                for a, b, d in bases:
                    y, rem = divmod(v, d)
                    x, rem2 = divmod(u-b*y, a)
                    if not rem and not rem2 and gcd(x, y) == 1:
                        hits.append((a, b, d))
                assert len(hits) == (c if n % c == 0 else 0)
                roots += 1
                if c == 1:
                    ordinary[u, v] = hits[0]
        for (u, v), basis in ordinary.items():
            for (x, y), other in ordinary.items():
                assert (basis == other) == ((u*y-v*x) % n == 0)
                pairs += 1
    print("HNF roots, ordered primitive pairs:", roots, pairs)


def residue_checks():
    # Check (12)-(13) before Fourier bounding. Representatives y,z,t mod S
    # come from a determinant-H completion, then w ranges over a full period.
    tests = shared = 0
    for u in range(2, 55):
        for h in (1, 2, 6, 18, 35, 60, 120):
            for s in (1, 2, 3, 5, 6, 7, 10, 15, 30):
                if gcd(s, h) > 1:
                    continue
                s0 = gcd(s, u)
                s1 = s // s0
                for base in (1, u+1, 2*u-1):
                    y = base % s
                    z0 = -h*pow(base, -1, u) % u
                    z = z0 % s
                    t = ((h+z0*base)//u) % s
                    const, rem = divmod(u*t-h-y*z, s)
                    assert not rem
                    seen = set()
                    for w in range(u):
                        v = y+s*w
                        if gcd(v, u) != 1:
                            continue
                        k = ((const-z*w)*pow(v, -1, u)) % u
                        assert (v*(z+s*k)+h-u*t) % (u*s) == 0
                        mod = u*s0
                        r = v % mod
                        assert r not in seen
                        seen.add(r)
                        inv = pow(s1, -1, mod)
                        assert (inv*(r-y)-s0*w) % mod == 0
                        assert (inv*((u*t-h)*pow(r, -1, mod)-z)-s0*k) % mod == 0
                        tests += 1
                        shared += s0 > 1
                    assert seen == {r for r in range(y % s0, u*s0, s0)
                                    if gcd(r, u*s0) == 1}
    print("residue graph points, including gcd(u,S)>1:", tests, shared)


def numerical():
    ns = (1000, 10000, 100000, 510510, 1000000, 2000000, 4000000)
    limit = max(ns)
    # byte codes: 1 -> +1, 2 -> -1, 0 -> 0.
    mu = bytearray([1]) * limit
    prime = bytearray([1]) * limit
    flip = bytes.maketrans(bytes([1, 2]), bytes([2, 1]))
    prime[0:2] = bytes(2)
    for p in range(2, limit):
        if not prime[p]:
            continue
        mu[p::p] = mu[p::p].translate(flip)
        if p*p < limit:
            prime[p*p::p] = bytes((limit-1)//p-p+1)
            mu[p*p::p*p] = bytes((limit-1)//(p*p))
    vals = (0, 1, -1)
    for m in range(1, 2000):
        assert sum(vals[mu[d]] for d in range(1, m+1) if m % d == 0) == (m == 1)
    def terms(n):
        p = prime.find(1, 2, n)
        while p != -1:
            k = p
            lp = log(p)
            while k < n:
                yield lp*vals[mu[n-k]]
                k *= p
            p = prime.find(1, p+1, n)
    print("N, sum, sum*log(N)/N")
    for n in ns:
        total = fsum(terms(n))
        print(f"{n:8d} {total:16.8f} {total*log(n)/n:+.9f}")


if __name__ == "__main__":
    start = perf_counter()
    lattice_checks()
    residue_checks()
    numerical()
    print(f"elapsed {perf_counter()-start:.3f}s")
