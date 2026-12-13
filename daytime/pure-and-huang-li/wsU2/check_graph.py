"""Small exact checks for the untwisted prime-divisor graph."""
from collections import Counter
from fractions import Fraction
from math import gcd, prod, isqrt
from check_trades import primes_table


def factor_table(n):
    spf = [0]*(n+1)
    for p in range(3, isqrt(n)+1, 2):
        if not spf[p]:
            for m in range(p*p, n+1, 2*p):
                if not spf[m]:
                    spf[m] = p
    return spf


def factors(spf, n):
    while n > 1:
        p = spf[n] or n
        yield p
        n //= p


def traces(n):
    prime = primes_table(n)
    spf = factor_table(n)
    vertices = [p for p in range(3, n-1, 2) if prime[p] and gcd(p, n) == 1]
    actual = {p for p in vertices if prime[n-p]}
    assert all(n-p in actual and n != 2*p for p in actual)
    assert len(actual) + prime[n//2] == sum(prime[m] and prime[n-m]
                                            for m in range(2, n-1))
    # Contract out true pairs. In the remaining block every nonzero column
    # is <= n/3, so larger rows cannot be on a closed walk either.
    core = {p for p in vertices if p not in actual and 3*p <= n}
    edges = {p: [(q, (n-p)//q) for q in set(factors(spf, n-p)) if q in core]
             for p in core}
    closed = [Counter() for _ in range(5)]

    def visit(p, depth, denominator):
        for q, a in edges[p]:
            assert a >= 3 and a % 2 == 1
            product = a*denominator
            if q == start:
                assert (product - (-1)**depth) % n == 0
                closed[depth][product] += 1
            if depth < 4:
                visit(q, depth+1, product)

    for start in core:
        visit(start, 1, 1)
    print(f"N={n} ordered_off_diagonal={len(actual)} diagonal={prime[n//2]}")
    for k in range(1, 5):
        error = sum((Fraction(cnt, a) for a, cnt in closed[k].items()), Fraction())
        print(f"  k={k} false_walks={sum(closed[k].values())} "
              f"trace_error={float(error):.12g}")


def determinant(m):
    rows = [[Fraction(x) for x in row] for row in m]
    size = len(rows)
    for i in range(size):
        assert rows[i][i]
        for j in range(i+1, size):
            c = rows[j][i]/rows[i][i]
            for k in range(i, size):
                rows[j][k] -= c*rows[i][k]
    return prod(rows[i][i] for i in range(size))


def local_test():
    n = 128
    u = (3, 5, 7, 11, 13, 23, 29, 41)
    d = (3, 1, 10, 21, 15, 14, 27, 30)
    eta = (3, 1, -22, -11, -17, -18, -5, -2)
    spf = factor_table(n)
    prime = primes_table(n)
    assert all(prime[p] and not prime[n-p] for p in u)
    assert {a*pow(5, j, n) % n for a in (1, -1) for j in range(32)} == set(range(1,n,2))
    rows = []
    for i, p in enumerate(u):
        f = Counter(factors(spf, n-p))
        assert set(f).issubset(u)
        assert pow(5, d[i], n) in (p, n-p)
        assert (sum(f[q]*a for q, a in zip(u, d))-d[i]) % 32 == 0
        assert sum(f[q]*a for q, a in zip(u, eta)) == eta[i]
        rows.append([Fraction(f[q]*q, n-p) for q in u])
    for sign in (1, -1):
        det = determinant([[int(i == j)+sign*v for j, v in enumerate(row)]
                           for i, row in enumerate(rows)])
        print(f"N=128 local det(I{sign:+}V)={det}")
        assert det and (sign < 0 or det.numerator % n == 0)


if __name__ == "__main__":
    for N in (46, 1000, 10**6, 2**20):
        traces(N)
    local_test()
