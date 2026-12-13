"""Exact finite checks for the signed obstruction. Run with python -B check.py."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
from math import isqrt
from fractions import Fraction
from collections import Counter
from itertools import accumulate


def data(X):
    H = 2 * (X.bit_length() - 1) + 4
    primes = []
    lam, a, b = [0] * (X+1), [0] * (X+1), [0] * (X+1)
    prime = bytearray(X+1)
    a[1] = lam[1] = 1
    for j in range(2, X+1):
        if not lam[j]:
            lam[j] = -1
            prime[j] = 1
            primes.append(j)
        for p in primes:
            if j*p > X:
                break
            lam[j*p] = -lam[j]
            if j % p == 0:
                break
    for p in primes:
        if p*p > X:
            break
        arr = a if p**3 <= X else b
        for j in range(2*p, X+1, p):
            arr[j] += 1
    return H, prime, lam, a, b


def kernel(m, r, H, lam, a, b):
    return lam[m]*lam[r]*(H+1-a[m]-a[r]-b[m]*b[r])


def signs(X):
    H, prime, lam, a, b = data(X)
    # Every type in one parity class can pair with every type of that class.
    # Checking the square [1,X]^2 also covers the rows with N <= X.
    groups = [Counter(), Counter()]
    for m in range(1, X+1):
        groups[m % 2][prime[m], lam[m], a[m], b[m]] += 1
    pp = other = high = low = 0
    for group in groups:
        for (p,s,u,v), c in group.items():
            for (q,t,w,z), f in group.items():
                g = s*t*(H+1-u-w-v*z)
                if p*q:
                    pp += c*f
                    assert g == H+1
                else:
                    other += c*f
                    high = max(high, g)
                    low = min(low, g)
                    assert -(H+1) <= g <= H
    assert pp + other == (X//2)**2 + ((X+1)//2)**2
    print("signs X H types all_pairs PP other min_other max_other:",
          X, H, sum(map(len, groups)), pp+other, pp, other, low, high)


def gram(X, D, E):
    H, prime, lam, a, b = data(X)
    # One dyadic box of the dispersion identity, complex conjugation unnecessary.
    # This uses the B(m)B(r) term. The m-side has an extra d,e-dependent sign.
    lhs = diagonal = offset = 0
    for d in range(D, 2*D):
        for e in range(E, 2*E):
            x = [0] * (X+1)
            y = [0] * (X+1)
            conv = [0] * (2*X+1)
            for m in range(d, X+1, d):
                x[m] = lam[m]*b[m]*(-1 if (m+d*e) % 5 < 2 else 1)
            for n in range(e, X+1, e):
                y[n] = lam[n]*b[n]
            for m in range(d, X+1, d):
                for n in range(e, X+1, e):
                    conv[m+n] += x[m]*y[n]
            lhs += sum(v*v for v in conv)
            diagonal += sum(v*v for v in x)*sum(v*v for v in y)
            for j in range(1, X//e):
                h = e*j
                if h % d == 0:
                    xx = sum(x[m]*x[m+h] for m in range(d, X+1-h, d))
                    yy = sum(y[n]*y[n+h] for n in range(e, X+1-h, e))
                    offset += 2*xx*yy
    assert lhs == diagonal + offset
    print("Gram X D E lhs diagonal off:", X, D, E, lhs, diagonal, offset)


def sample(X, L, P):
    H, prime, lam, a, b = data(X)
    divisors = [[] for _ in range(X+1)]
    for d in range(1, L+1):
        for j in range(d, X+1, d):
            divisors[j].append(d)
    ns = list(range(X//2+2, X+1, X//32))
    counts = []
    for N in ns:
        v = [0]*(N+1)
        for m in range(1, N):
            v[m] = kernel(m, N-m, H, lam, a, b)
        pp = sum(prime[m]*prime[N-m] for m in range(1, N))
        assert sum(v[m] for m in range(1,N) if prime[m]*prime[N-m]) == (H+1)*pp
        total, conditioned = 0, 0
        # Max over all intervals is max(prefix)-min(prefix), separately per cell.
        # Within each cell, contributions arrive in increasing m order.
        values = {}
        for m in range(1, N):
            for d in divisors[m]:
                limit = L//d
                for e in divisors[N-m]:
                    if e > limit:
                        break
                    key = d,e
                    if key not in values:
                        values[key] = [0,0,0]
                    w = values[key]
                    w[0] += v[m]
                    w[1] = min(w[1], w[0])
                    w[2] = max(w[2], w[0])
        total = sum(w[2]-w[1] for w in values.values())
        for e in range(1,P+1):
            pre = list(accumulate((v[N-r]*prime[N-r] for r in range(e,N,e)), initial=0))
            conditioned += max(pre)-min(pre)
        if N == ns[0] and X <= 4096:
            direct = 0
            for d in range(1,L+1):
                for e in range(1,L//d+1):
                    pre = list(accumulate((v[m] for m in range(d,N,d) if (N-m)%e == 0),initial=0))
                    direct += max(pre)-min(pre)
            assert total == direct
        counts.append((N, pp, abs(sum(v)), total, conditioned))
    s = [sum(t) for t in zip(*counts)]
    print("sample X H L P ncenters sumN sumPP sumabs sumordinary sumconditioned:",
          X,H,L,P,len(ns),*s)
    print("  ratios to H*sumN:", *(f"{float(Fraction(x,H*s[0])):.7f}" for x in s[2:]))


def finite_row(N=10**6):
    """Compute a finite upper bound on all certificates in a small test class."""
    _, prime, lam, a, b = data(N)
    # Values zero and one for primes are checked independently by Eratosthenes.
    marked = bytearray([1])*(N+1)
    marked[0] = marked[1] = 0
    for p in range(2,isqrt(N)+1):
        if marked[p]:
            marked[p*p::p] = bytes((N-p*p)//p+1)
    assert marked == prime
    Cmax = max(a[m]+a[N-m]+b[m]*b[N-m] for m in range(1,N) if lam[m]!=lam[N-m])
    h = max(1, Cmax//2)
    total = pp = fixed_15 = square_change = signed_15 = 0
    v = [0]*N
    for r in range(1,N):
        m = N-r
        t = prime[m]*prime[r]
        z = kernel(m, r, h, lam, a, b)
        assert (z == h+1) if t else (z <= h)
        pp += t
        total += z
        v[r] = prime[m]*z
        if m % 2 and (m%15 == 0 or r%15 == 0):
            assert not t
            delta = lam[m]*lam[r]
            fixed_15 += 1
            signed_15 += delta
            square_change += (1+delta)**2-1
    assert square_change == 2*signed_15+fixed_15
    col = [sum(v[e::e]) for e in range(1,10)]
    budget = list(accumulate([abs(total)]+[2*abs(y) for y in col]))
    assert budget[8] < pp <= budget[9]
    print("finite N Cmax h PP sumg columns:", N, Cmax, h, pp, total, col)
    print("  budgets 0..9:", budget, "bound at 8:", Fraction(budget[8]-pp,h))
    print("  15-shadow count, signed, square change:", fixed_15,signed_15,square_change)


def boundary():
    """Check the exact cutoff mechanism on the quotient, not a prime-pair count."""
    limit = 2*10**6
    _, prime, lam, _, _ = data(limit)
    omega = bytearray(limit+1)
    for p in range(2, limit+1):
        if prime[p]:
            for j in range(p,limit+1,p):
                omega[j] += 1
    for z in [10**3,10**4,10**5,10**6]:
        truncated = bytearray(2*z+1)
        for p in range(2,z+1):
            if prime[p]:
                for j in range(p,2*z+1,p):
                    truncated[j] += 1
        ks = range(z+1,2*z,2)
        c = sum(prime[k] for k in ks)
        w = sum(lam[k]*omega[k] for k in ks)
        cut = sum(lam[k]*truncated[k] for k in ks)
        assert cut-w == c
        print("boundary z primes signed_omega signed_truncated:",z,c,w,cut)


if __name__ == "__main__":
    for x in [64, 729, 4096, 10**6]:
        signs(x)
    gram(512, 4, 8)
    gram(1024, 8, 8)
    for x in [4096,16384,65536]:
        sample(x, isqrt(x), isqrt(isqrt(x)))
    finite_row()
    boundary()
