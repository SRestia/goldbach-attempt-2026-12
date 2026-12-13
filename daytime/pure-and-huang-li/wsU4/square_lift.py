"""Exact finite checks for the square-dilation covering condition.

Run python -B square_lift.py.  Only the standard library is used.
The program writes its results to stdout and creates no data files.
"""
from math import gcd, isqrt, prod


def primes_to(n):
    sieve = bytearray(b"\x01") * (n + 1)
    sieve[:2] = b"\x00\x00"
    for p in range(2, isqrt(n) + 1):
        if sieve[p]:
            sieve[p*p::p] = bytes((n - p*p) // p + 1)
    return [i for i, flag in enumerate(sieve) if flag]


def candidates(ps, x):
    """CRT on the first few primes, then test remaining signs individually."""
    assert ps[0] == 2
    m, classes = 8, [7]
    tail = []
    for p in ps[1:]:
        # r = 3 mod 4, so (p/r) = (-r/p).
        ok = {(-a*a) % p for a in range(1, p)}
        if p <= 13:
            classes = [v + j*m for v in classes for j in range(p)
                       if (v + j*m) % p in ok]
            m *= p
        else:
            tail.append((p, ok))
    for c in classes:
        for r in range(x + (c - x) % m, 2*x, m):
            if all(r % p in ok for p, ok in tail):
                yield r


def all_residues(r, y):
    return r % 4 == 3 and all(pow(a, (r-1)//2, r) == 1
                               for a in range(1, y+1))


def special_primes(y):
    ps = primes_to(y)
    k = len(ps)
    x = 8**k
    trial = primes_to(isqrt(2*x))
    # Fermat only rejects composites. The full trial division certifies primes.
    found = [r for r in candidates(ps, x) if pow(2, r-1, r) == 1 and
             all(r % p for p in trial)]
    assert len(found) == len(set(found))
    assert all(all_residues(r, y) for r in found)
    if k <= 6:
        brute = [r for r in primes_to(2*x) if r >= x and all_residues(r, y)]
        assert sorted(found) == brute
    print(y, k, x, 4**k // (k*k), len(found), min(found, default=None))
    return found


def raw_lift(n, r, x, support):
    """Direct search for all ordered lifts, using only integer squares."""
    target = n*r*r
    for p in support:
        for a in range(1, min(2*x-1, isqrt((target-1)//p))+1):
            left = target - p*a*a
            for q in support:
                if left % q == 0:
                    b = isqrt(left//q)
                    if 0 < b < 2*x and q*b*b == left:
                        yield p, q, a, b


def small_check():
    # An actual coefficient deletion. Count false lifts even on prime radii.
    y, n = 11, 10
    ps = primes_to(y)
    x = 8**len(ps)
    kept = [p for p in ps if p not in (5, 7)]
    assert not any(p+q == n for p in kept for q in kept)
    # Compute an example away from special primes using the 2,2 term.
    # If r=u^2+v^2, take (a+ib)=(2+i)(u+iv)^2.
    radii = {r for r in primes_to(2*x) if r >= x}
    fake = {}
    for u in range(1, isqrt(2*x)+1):
        for v in range(1, isqrt(2*x-u*u)+1):
            r = u*u + v*v
            if r not in radii:
                continue
            h, j = u*u-v*v, 2*u*v
            for sign in (1, -1):
                a, b = abs(2*h-sign*j), abs(h+sign*2*j)
                if 0 < a < 2*x and 0 < b < 2*x:
                    assert 2*a*a+2*b*b == n*r*r and not all_residues(r, y)
                    fake[r] = a, b
    print("N=10, removed 5,7. Prime radii, certified spurious radii:",
          len(radii), len(fake))
    r0 = min(fake)
    r1 = min(r for r in radii if all_residues(r, y))
    for r in (r0, r1):
        lifts = list(raw_lift(n, r, x, ps))
        survivors = [e for e in lifts if e[0] in kept and e[1] in kept]
        if r == r1:
            assert lifts == [(3, 7, r, r), (5, 5, r, r), (7, 3, r, r)]
        else:
            assert survivors
        print("r, all lifts, lifts after deletion:", r, lifts, survivors)


def certify_radius(r):
    """Certify primality by exhibiting order r+1 in (Z/r)[i]."""
    factors = [2]*5 + [3,3,5,7,7,11,13,17,19,23,29,31,37,41,43,47,211]
    assert prod(factors) == r+1
    assert set(factors) <= set(primes_to(211))
    inv = pow(197, -1, r)
    g = (195*inv % r, 28*inv % r)

    def mul(u, v):
        a, b = u
        c, d = v
        return ((a*c-b*d) % r, (a*d+b*c) % r)

    def power(e):
        t, z = g, (1, 0)
        while e:
            if e & 1:
                z = mul(z, t)
            t = mul(t, t)
            e //= 2
        return z

    assert power(r+1) == (1, 0)
    for p in set(factors):
        a, b = power((r+1)//p)
        assert gcd(a-1, b, r) == 1
    # Modulo any prime d|r, the element still has order r+1.
    # A divisor d<=sqrt(r) is impossible in a ring of size d^2.


def signed_check():
    n = y = 98
    ps = primes_to(y)
    x = 8**len(ps)
    r = 43593226026393687003359
    certify_radius(r)
    assert x <= r < 2*x and all_residues(r, y)
    pos = [84, 65, 63, 77, 33, 35]
    neg = [96, 95, 93, 91, 87, 85]
    assert all(sum(t % p == 0 for p in ps) >= 2 for t in pos + neg)
    P = [int(i in ps) for i in range(y+1)]
    f = [P[i]+(i in pos)-(i in neg) for i in range(y+1)]
    delta = [sum(f[d::d])-sum(P[d::d]) for d in range(1, 8)]
    assert delta[:6] == [0]*6 and delta[6] != 0
    # The certificate and the signs force both roots to be r.
    pairs = [(p, n-p) for p in ps if P[n-p]]
    signed = sum(f[n-p] for p in ps)
    assert len(pairs) == 6 and signed == 0
    print("N=98, certified r:", r)
    print("pairs, signed coefficient, divisibility deltas at d=1..7:",
          pairs, signed, delta)


def model_check():
    """Exercise the sparse core in the separating model, without using primes."""
    residues = range(3)
    count = 0
    for m in (3, 5, 17, 19, 23, 31):
        assert m % 7 in (2, 3, 4, 5)
        correction = {}
        for n7 in range(7):
            for base in range(210):
                # For fixed N mod 7 and provisional s mod 210, impose
                # s odd, 5|s and both final residue restrictions mod 7.
                correction[n7, base] = [
                    e for e in range(210) if (base+e) % 10 == 5
                    and (n7-base-e) % 7 in residues
                    and (m*m*(base+e)) % 7 in residues]
        for n in range(2**80, 2**80 + 20000, 2):
            L = 1 << ((n.bit_length()-1)//4)
            h = (n//L) % L
            base = L*L + h*L
            e = next(e for e in correction[n % 7, base % 210]
                     if (n-base-e) % 3 == 0)
            s = base+e
            c, d = n-s, m*m*s
            assert 0 < c <= n and 0 < d <= n and m**16 <= n
            assert c % 6 == 3 and d % 10 == 5
            assert c % 7 in residues and d % 7 in residues
            assert c % (L*L) < L or c % (L*L) >= L*L-209
            assert c*m*m + d == n*m*m
            count += 1
    print("Sparse core: number of exact factorizations checked:", count)


if __name__ == "__main__":
    print("Y k X floor(4^k/k^2) count smallest")
    for bound in (5, 7, 11, 13, 17, 19, 23, 29):
        special_primes(bound)
    small_check()
    signed_check()
    model_check()
