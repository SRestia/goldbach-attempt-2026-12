"""Independent modular congruence checks for H11 §§4-5. No primality input."""
from collections import Counter
from fractions import Fraction
from math import gcd, lcm
from random import Random

rng = Random(20261213)
def smooth_part(n, g):
    r = 1
    while (a := gcd(n, g)) > 1:
        r *= a
        n //= a
    return r

def phase(h, a, q):
    return Fraction(h * pow(a, -1, q), q)

count = Counter()
for _ in range(220000):
    d = rng.randrange(1, 18)
    N = d * rng.randrange(1, 2500)
    q = d * rng.randrange(3, 410)
    e = rng.choice([3, 5, 7, 11, 13, 17])
    if N % e == 0:
        continue
    h = rng.randrange(-333, 334)
    r = rng.randrange(-82, 83)
    if not r:
        continue
    n = rng.randrange(1, 172002)
    n2 = n - q*e*r
    if n2 <= 0 or gcd(n*n2, N*q*e) > 1:
        continue
    g = gcd(n, n2)
    b1 = smooth_part(n, g)
    b2 = smooth_part(n2, g)
    r0 = smooth_part(abs(r), g)
    r1 = abs(r)//r0
    c = n//b1
    ell = gcd(n2//b2, rng.randrange(1, 5000))
    k = n2//b2//ell
    s = d*r1
    u = b1*b2*k
    B = b1*b1
    A = N*r0//d
    sign = -1 if r < 0 else 1
    assert gcd(b1*b2, s*e) == gcd(c*u*ell, s*e) == gcd(c, u*ell) == 1
    assert (u*ell - B*c) % (s*e) == 0
    diff = phase(N*h, n, q) - Fraction(N*h, n*q) - phase(-N*h, q*c, b1)
    diff -= phase(sign*A*h*e*s, u*ell, c)
    assert diff.denominator == 1
    count["phase"] += 1
    count["negative_r"] += r < 0
    count["nontrivial_B"] += b1 > 1
    count["e_divides_s"] += s % e == 0

for _ in range(550000):
    c = rng.randrange(1, 2700)
    s = rng.randrange(1, 110)
    B = rng.randrange(1, 80)**2
    e1, e2 = rng.choices((2, 3, 5, 7, 11), k=2)
    l1 = rng.randrange(1, 1000)
    l2 = l1 + s * rng.randrange(0, 900)
    h1, h2 = rng.choices(range(-333, 334), k=2)
    if gcd(B, s*e1*e2) > 1 or gcd(l1, s*e1) > 1 or gcd(l2, s*e2) > 1:
        continue
    if gcd(c, l1*l2*e1*e2) > 1:
        continue
    E = lcm(e1, e2)
    m1 = pow(l1, -1, s*e1)
    m2 = pow(l2, -1, s*e2)
    common = [a for a in range(m1, s*E, s*e1) if (a-m2) % (s*e2) == 0]
    common_u = [a for a in range((B*c*m1) % (s*e1), s*E, s*e1)
                if (a-B*c*m2) % (s*e2) == 0]
    assert len(common) == len(common_u) == int(e1 != e2 or (l1-l2) % (s*e1) == 0)
    if not common:
        count["rejected"] += 1
        continue
    m0, = common
    assert common_u[0] == B*c*m0 % (s*E)
    t = rng.randrange(-500, 501)
    u = B*c*m0 + s*E*t
    t1 = (u - B*c*m1)//(s*e1)
    t2 = (u - B*c*m2)//(s*e2)
    assert gcd(t1, c) == gcd(t2, c) == gcd(t, c)
    if gcd(t, c) > 1:
        count["zero"] += 1
        continue
    L = lcm(l1, l2)
    p = E*L
    z = h1*e1*(L//l1) - h2*e2*(L//l2)
    diff = phase(h1, l1*t1, c) - phase(h2, l2*t2, c) - phase(z, p*t, c)
    assert diff.denominator == 1
    count["two_terms"] += 1
    count["noncoprime_c_s"] += gcd(c, s) > 1
    count["e1_divides_s"] += s % e1 == 0
    count["e1_eq_e2_divides_s"] += e1 == e2 and s % e1 == 0
    count["cross"] += gcd(l1*l2, e1*e2) > 1

assert min(count.values()) > 0
print("H11 (11.7) through (11.12) modular identities passed")
for k, v in count.items():
    print(f"{k} = {v}")
