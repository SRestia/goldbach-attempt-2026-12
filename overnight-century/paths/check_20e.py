"""Check exact cancellations underlying Z41 and Z45, before estimating repeated labels."""
from collections import Counter
from functools import cache
from itertools import product
from math import comb, factorial, gcd, prod
from random import Random


bands = ((3, 5, 7, 11), (13, 17, 19))
sizes = tuple(map(len, bands))
V = 913
N = 2**80
rng = Random(20261213)
c = [rng.randrange(-5, 6) if v % 2 else 0 for v in range(V+1)]


def fall(n, k):
    return prod(range(n-k+1, n+1)) if n >= k else 0


def b(k, r):
    return comb(k, r)**2 * factorial(k-r)


@cache
def kernel(x, y):
    return sum(c[x*h]*c[y*h] for h in range(1, V//max(x, y)+1))


@cache
def reduced(x, y):
    g = gcd(x, y)
    return kernel(x//g, y//g)


@cache
def words(k, simple=False):
    positions = [band for band, n in zip(bands, k) for _ in range(n)]
    return Counter(prod(row) for row in product(*positions)
                   if not simple or len(set(row)) == len(row))


def moment(k, simple=False):
    W = words(k, simple)
    assert max(W, default=1)*V < N
    a = sum(mx*my*reduced(x, y) for x, mx in W.items() for y, my in W.items())
    w = Counter()
    for x, mx in W.items():
        for v in range(1, V+1, 2):
            w[x*v % N] += mx*c[v]
    assert a == sum(t*t for t in w.values())
    return a


@cache
def disjoint(k):
    W = words(k, True)
    return sum(mx*my*kernel(x, y) for x, mx in W.items() for y, my in W.items()
               if gcd(x, y) == 1)


def simple_coeff(k):
    val = 0
    for r in product(*(range(n+1) for n in k)):
        coeff = prod(b(n, m)*fall(B-2*m, n-m)
                     for n, m, B in zip(k, r, sizes))
        val += coeff*disjoint(r)
    return val


def covariance(i, j):
    ai, aj = bands[i], bands[j]
    center = sum(reduced(a*u, b*v)
                 for a, b, u, v in product(ai, ai, aj, aj)
                 if a != b and u != v and a*u != b*v)
    two = sum(kernel(a*u, b*v)
              for a, b, u, v in product(ai, ai, aj, aj)
              if gcd(a*u, b*v) == 1)
    one = sum(kernel(a, b) for a, b in product(ai, ai) if a != b)
    assert center == two + (i == j)*2*(len(ai)-2)*one
    print(f"bands {i},{j} centered={center} coprime={two} repeated={center-two}")


if __name__ == "__main__":
    for i, j in product(range(2), repeat=2):
        covariance(i, j)
    for k in range(24):
        for j in range(k+1):
            coeff = sum(b(k, r)*(-1)**(r+j)*factorial(r)*comb(r, j)//factorial(j)
                        for r in range(j, k+1))
            assert coeff == int(j == k)
    tests = 0
    for k in product(range(6), repeat=2):
        if sum(k) > 5:
            continue
        moment(k)
        assert moment(k, True) == simple_coeff(k)
        tests += 1
    print("checked", tests, "mixed moments, both ordinary and no repeated labels per row")
    print("checked Laguerre identity through degree 23")
