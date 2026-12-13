"""Finite algebra checks for F2_proof.md. No asymptotic claim is tested."""
from math import gcd, lcm, log, isclose
from random import Random


def arithmetic(limit):
    mu = [1] * (limit + 1)
    lam = [0.0] * (limit + 1)
    divs = [[] for _ in mu]
    for d in range(1, limit + 1):
        for m in range(d, limit + 1, d):
            divs[m].append(d)
        if len(divs[d]) != 2:
            continue
        for m in range(d, limit + 1, d):
            mu[m] = -mu[m]
        for m in range(d * d, limit + 1, d * d):
            mu[m] = 0
        m = d
        while m <= limit:
            lam[m] = log(d)
            m *= d
    return mu, lam, divs


def check_equal(x, y):
    assert isclose(x, y, abs_tol=1e-9, rel_tol=1e-11), (x, y)


def smooth(t):
    x = max(0.0, min(1.0, t + 2))
    return 1 - x**3 * (10 - 15 * x + 6 * x**2)


def run():
    limit = 2048
    mu, lam, divs = arithmetic(limit)
    for m in range(1, limit + 1):
        for q in divs[m]:
            assert mu[m] * mu[q] == mu[m] ** 2 * mu[m // q]
        for cut in (1, 2, 5, 13):
            total = lam[m] if m <= cut else 0
            total += sum(mu[d] * log(m // d) for d in divs[m] if d <= cut)
            for d in divs[m]:
                for ell in divs[m // d]:
                    if d <= cut and ell <= cut:
                        total -= mu[d] * lam[ell]
                    elif d > cut and ell > cut:
                        total += mu[d] * lam[ell]
            check_equal(total, lam[m])

    rng = Random(260712)
    for _ in range(500):
        N = 2 * rng.randrange(2, limit // 2 + 1)
        y = rng.randrange(N)
        K = rng.randrange(1, N)
        c, H = log(N) / 2, 0.08 * log(N)
        base = sum(lam[n]*mu[N-n]**2*lam[N-n] for n in range(1, y+1))
        T = [0.0]*N
        for q in range(1, N):
            T[q] = sum(lam[N-m]*mu[m] for m in range(q, N, q) if N-m <= y)
            if not mu[q]:
                assert T[q] == 0
        left = sum(mu[q]*log(q)*T[q] for q in range(1, K+1))
        right = sum(mu[d] * lam[N-m] * mu[m]**2 * log(m//d)
                    for d in range(1, N)
                    for m in range((K+1)*d, N, d) if N-m <= y)
        check_equal(left + right, base)
        u = v = mid = 0.0
        for q in range(1, N):
            t = (log(q) - c)/H
            common = mu[q]*(log(q) - c)*T[q]
            u += common*smooth(t)
            mid += common*(1 - smooth(t) - smooth(-t))
        for m in range(N-y, N):
            for d in divs[m]:
                l = log(m//d)-c
                v += lam[N-m] * mu[m]**2 * mu[d] * l * smooth(-l/H)
        check_equal(u + mid + v + (c*lam[N-1] if y == N-1 else 0), base)

    for _ in range(15000):
        N = 2 * rng.randrange(2, limit // 2 + 1)
        d, j, r = (rng.randrange(1, 120) for _ in range(3))
        if not mu[d]:
            continue
        a = rng.randrange(r)
        b = gcd(d, r*j)
        k = d//b
        assert lcm(d*r, j*j) == k*lcm(b*r, j*j)
        expected = (a*b) % gcd(b*r, j*j) == 0
        assert expected == ((a*d) % gcd(d*r, j*j) == 0)
        if expected:
            u = d*r
            v = j*j
            g = gcd(u, v)
            m = a*d + u * ((-(a*d//g)*pow(u//g, -1, v//g)) % (v//g))
            assert m % v == 0
            assert (gcd(N-m, lcm(u, v)) == 1) == (
                gcd(N, b*k*j) == 1 and gcd(N-a*b*k, r) == 1)

    def moya(bounded):
        return sum(mu[q]*lam[10-m]*mu[m]*log(q/m)
                   for q in range(1, 5) for m in range(q, 10, q)
                   if not bounded or m > 2*q)
    check_equal(moya(False)-moya(True), 2*log(2)**2)
    print("OK: divisor identities through 2048; 500 endpoint/smooth cases; "
          "15000 CRT draws (squarefree d retained); Moya N=10, alpha=2.")


if __name__ == "__main__":
    run()
