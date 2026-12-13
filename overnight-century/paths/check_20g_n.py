"""Finite identities only. No use of numerical data to estimate an asymptotic constant."""
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod
from random import Random


def prime(n):
    return n > 1 and all(n % i for i in range(2, isqrt(n) + 1))


def divisors(n):
    return [i for i in range(1, n + 1) if n % i == 0]


def mu(n):
    factors = [p for p in divisors(n) if prime(p)]
    return (-1) ** len(factors) if prod(factors) == n else 0


def phi(n):
    return sum(gcd(i, n) == 1 for i in range(n))


def ram(n, d):
    return sum(k * mu(n // k) for k in divisors(gcd(n, abs(d))))


rng = Random(20261213)
checks = defaultdict(int)
for q in range(2, 30):
    arr = [complex(rng.randint(-4, 4), rng.randint(-4, 4)) for _ in range(q)]
    F = sum(arr)
    E = [q * x - F for x in arr]
    for _ in range(15):
        pi = rng.sample(range(q), q)
        S = q * sum(z * arr[pi[j]].conjugate() for j, z in enumerate(arr))
        z0 = S - F * F.conjugate()
        assert q * z0 == sum(z * E[pi[j]].conjugate() for j, z in enumerate(E))
        assert abs(z0) * q <= sum((z * z.conjugate()).real for z in E) + 1e-6
        checks["permutation"] += 1


N0 = 13
labels = [(1, 1), (1, 2), (1, 3), (2, 2), (2, 3)]
rs = (5, 7, 11)


def center(h, r):
    out = []
    for a, b in labels:
        row = []
        for c, d in labels:
            if (a*b - c*d) % r == 0:
                row.append(0)
            else:
                row.append(r * ((N0*(a+b-c-d) - h*(a*b-c*d)) % r == 0) - 1)
        out.append(row)
    return out


def trace(M, j):
    return sum(prod(M[x][y] for x, y in zip(idx, idx[1:] + idx[:1]))
               for idx in product(range(len(M)), repeat=j))


for j in (2, 3):
    period = prod(rs)
    target = sum((period // r) * sum(trace(center(h, r), j) for h in range(r)) for r in rs)
    for residue in (0, 1, 2):
        value = 0
        for k in range(period):
            h = 3*k + residue
            M = [list(map(sum, zip(*rows))) for rows in zip(*(center(h, r) for r in rs))]
            value += trace(M, j)
        assert value == target
        checks["CRT_trace"] += 1


for g, r in ((3, 5), (3, 7), (5, 7)):
    for h in range(1, 16):
        if gcd(h, g*r) != 1:
            continue
        weights = {a: rng.randint(-3, 3) for a in range(8, 17)}
        for kind in ("sum", "product"):
            twist = (lambda a, b: a + h*b) if kind == "sum" else (
                lambda a, b: N0*(a+b)-h*a*b)
            mass = defaultdict(int)
            inner = defaultdict(int)
            for a, b in product(weights, repeat=2):
                z = weights[a]*weights[b]
                mass[a % g, b % g, twist(a, b) % r] += z
                inner[a % g, b % g] += z
            variance = g*g*r*sum(z*z for z in mass.values()) - sum(weights.values())**4
            base = g*g*sum(z*z for z in inner.values()) - sum(weights.values())**4
            delta = 0
            for i, j in inner:
                vals = [mass[i, j, t] for t in range(r)]
                delta += r*sum(z*z for z in vals) - sum(vals)**2
            assert variance == base + g*g*delta
            checks["grid"] += 1
        for a, b, c, d in product(weights, repeat=4):
            if (c-a) % g or (d-b) % g:
                continue
            u, v = (c-a)//g, (d-b)//g
            p = lambda x: N0-h*x
            t = u*p(b)+v*p(a)-g*h*u*v
            assert p(c)*p(d)-p(a)*p(b) == -g*h*t
            assert ((c+h*d-a-h*b) % r == 0) == ((u+h*v) % r == 0)
            assert ((p(c)*p(d)-p(a)*p(b)) % r == 0) == (t % r == 0)
            checks["grid_identity"] += 1


for x, y in product(range(17), repeat=2):
    assert x**4-4*x*y**3+3*y**4 == (x-y)**2*(x*x+2*x*y+3*y*y) >= (x-y)**4
    checks["fourth_power"] += 1

for n in range(1, 80):
    for k in range(-30, 31):
        m = n // gcd(n, k)
        assert ram(n, k) * phi(m) == mu(m) * phi(n)
        checks["ramanujan"] += 1

for d in range(-210, 211):
    P = 2*3*5*7
    weight = Fraction(P, phi(P))*int(gcd(P, d) == 1)
    assert sum(Fraction(mu(m)*ram(m, d), phi(m)) for m in divisors(P)) == weight
    checks["local_sieve"] += 1


N, Y = 12000, 31
H = N // Y
labels = [a for a in range(Y, 2*Y) if prime(a) and N % a]
p = lambda a, h: N-a*h
counts = {}
factors = {}
for a, b in product(labels, repeat=2):
    if a == b:
        continue
    rows = [h for h in range(1, H+1) if gcd(h, N) == 1 and prime(p(a,h)) and prime(p(b,h))]
    counts[a,b] = len(rows)
    for g in (7, 11, 13):
        if (a-b) % g:
            continue
        for h, t in product(rows, repeat=2):
            diff = p(b,h)-p(a,t)
            if not diff:
                continue
            n = abs(diff)
            if n not in factors:
                m = n
                for j in range(2, isqrt(n)+1):
                    while m % j == 0:
                        m //= j
                factors[n] = m
            q = factors[n]
            if q <= H or len({a,b,g,q,p(a,h),p(a,t),p(b,h),p(b,t)}) < 8:
                continue
            assert prime(q)
            assert a*t-b*h == diff and diff % q == 0
            assert N*(b-a)+a*p(b,h) == b*p(a,h)
            assert b*p(a,t)-N*(b-a) == a*p(b,t)
            assert h == (N-p(b,h))//b and t == (N-p(a,t))//a
            checks["eight_primes"] += 1

assert checks["eight_primes"] > 0
box = sum(Fraction(max(a,b),Y) * c*c for (a,b),c in counts.items())
normalizer = sum(Fraction(Y,max(a,b)) for a,b in counts)
assert sum(counts.values())**2 <= box*normalizer
checks["rectangle"] += 1
for name, value in checks.items():
    print(f"{name} {value}")
