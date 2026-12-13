"""Exact residue checks for paths 14B, equations U6 and U9."""
from itertools import product
from math import gcd, lcm
from random import Random


def split(a, t):
    u = 1
    while (d := gcd(a, t)) > 1:
        u *= d
        a //= d
    return u, a


def first(c, a, b, g, m, n, j):
    """m and n stand for the reduced m' and n'."""
    t = gcd(a, b)
    u, x = split(a // t, t)
    v, y = split(b // t, t)
    L = t * u * v
    assert gcd(a, g*m) == gcd(b, g*n) == gcd(m, n) == 1
    assert (v*y-u*x) % g == 0
    r = (v*y-u*x) // g
    h = c * pow(a, -1, g*m) % (g*m)
    h += g*m * ((c-b*h)//g * pow(b*m, -1, n) % n)
    assert (c-a*h) % (g*m) == (c-b*h) % (g*n) == 0
    yp = (c-b*h)//(g*n)
    z1 = -c * j * r * pow(x*n, -1, L*y*m)
    z2 = c * j * pow(g*m*x*n, -1, t*u)
    assert (u*j*yp-z1-v*y*m*z2) % (L*y*m) == 0
    return t, u, v, x, y, r, z1


def check_first():
    total = common = powers = crossed = 0
    for a, b in product(range(3, 31), repeat=2):
        if a == b:
            continue
        for g in range(1, 9):
            if (a-b) % g or gcd(g, a*b) > 1:
                continue
            for m, n in product(range(1, 11), repeat=2):
                if gcd(a, m) * gcd(b, n) * gcd(m, n) > 1:
                    continue
                for j in (-3, 1, 4):
                    t, u, v, x, y, _, _ = first(101, a, b, g, m, n, j)
                    total += 1
                    common += t > 1
                    powers += u*v > 1
                    crossed += gcd(m, y) * gcd(n, x) > 1
    return total, common, powers, crossed


def check_second():
    rng = Random(29)
    total = powers = proper = equal = 0
    for _ in range(80000):
        t = rng.choice([1, 2, 3, 4, 6, 10, 12, 15])
        u = rng.choice([1, t, t*t])
        v = 1 if u > 1 else rng.choice([1, t, t*t])
        palette = [p for p in [2, 3, 5, 7, 11, 13, 17, 19] if t % p]
        rng.shuffle(palette)
        red, blue = palette[:3], palette[3:]
        def label(primes):
            return rng.choice(primes) * rng.choice([1, *primes])
        x, X = label(red), label(red)
        y, Y = label(blue), label(blue)
        A, B, L = lcm(x, X), lcm(y, Y), t*u*v
        g = rng.choice([1, 1, 1, gcd(v*y-u*x, v*Y-u*X)])
        if gcd(g, A*B*t) != 1:
            continue
        m, n = rng.randrange(1, 46), rng.randrange(1, 46)
        if gcd(m, A*t)*gcd(n, B*t)*gcd(m, n) > 1:
            continue
        c = 1000003
        j, J = rng.choice([-1, 1, 2]), rng.choice([-3, 1, 2])
        *_, r, z = first(c, t*u*x, t*v*y, g, m, n, j)
        *_, R, Z = first(c, t*u*X, t*v*Y, g, m, n, J)
        R1 = r * (A//x) * (B//y)
        R2 = R * (A//X) * (B//Y)
        K = J*R2-j*R1
        assert gcd((A//x)*(B//y), R2) == 1
        assert abs(R1)//gcd(R1, R2) >= (A//x)*(B//y)
        phase = c*K*pow(A*n, -1, L*B*m)
        assert (z*(B//y)-Z*(B//Y)-phase) % (L*B*m) == 0
        if K == 0:
            assert (X*Y) % (x*y//gcd(j, x*y)) == 0
            equal += 1
        powers += u*v > 1
        proper += max(x,X) < A < x*X or max(y,Y) < B < y*Y
        total += 1
    return total, powers, proper, equal


if __name__ == "__main__":
    print("U6 (total, common, powers, crossed):", check_first())
    print("U9 (total, powers, proper lcm, K=0):", check_second())
