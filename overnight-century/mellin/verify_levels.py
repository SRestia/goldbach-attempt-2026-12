"""M30、M34–37 中有限公式的独立枚举核对。"""

from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt, prod


def valuation(n, p):
    if n == 0:
        return float("inf")
    j = 0
    while n % p == 0:
        n //= p
        j += 1
    return j


def divisors(n):
    return [i for i in range(1, n + 1) if n % i == 0]


def primes(n):
    return [p for p in range(2, n + 1) if len(divisors(p)) == 2]


def matrix_product(A, B, modulus):
    a, b, c, d = A
    h, j, t, l = B
    return tuple(z % modulus for z in
                 (a*h+b*t, a*j+b*l, c*h+d*t, c*j+d*l))


def check_four_steps():
    count = 0
    for q in (2, 3, 4, 5, 6, 8, 9, 10, 12):
        units = [x for x in range(q) if gcd(x, q) == 1]
        all_matrices = [(a, b, c, d) for a, b, c, d in
                        product(range(q), repeat=4) if (a*d-b*c) % q == 1]
        indexed = [[R for R in all_matrices if R[2] == c] for c in range(q)]
        for c, matrices in enumerate(indexed):
            assert len(matrices) == q*sum(gcd(x, c, q) == 1 for x in range(q))
        for second, third in [(1, 1), (1, 0), (2 % q, 3 % q), (0, 0)]:
            start = {(1, 0, 0, 1): 1}
            denominator = 1
            for i, c in enumerate((1, second, third, 1)):
                fixed = all_matrices[(37*i+3) % len(all_matrices)]
                step = {}
                for R, mult in start.items():
                    A = matrix_product(R, fixed, q)
                    for B in indexed[c]:
                        W = matrix_product(A, B, q)
                        step[W] = step.get(W, 0) + mult
                denominator *= len(indexed[c])
                start = step
            # 用平方根的有理下界验证上界，避免浮点误差。
            rhs = sum(F(d, sum(gcd(x, d) == 1 for x in range(d)))**3
                      * F(isqrt(gcd(second, d)*gcd(third, d)*10**24), 10**12)
                      for d in divisors(q))
            empirical = F(max(start.values())*len(all_matrices), denominator)
            assert empirical <= rhs
            if len(units) == q-1 and second and third:
                assert empirical < 2
            count += 1
    print("M30 four-step distributions", count)


def check_matrix(p, d, a, b, c, e, check_any):
    q = p**d
    fdet = a*e-b*c
    target = int(all(x % q == 0 for x in (a, b, c, e)))
    rank_test = (a + e) % q == 0 and fdet % p**(2*d-1) == 0
    if not check_any and not rank_test:
        return 0
    P = {-1: F(1), 0: F(1)}
    L = {}
    kappa = {0: F(1)}
    K = {0: F(1)}
    for j in range(1, d+1):
        r = p**j
        zero = 0
        quadratic = 0
        primitive = 0
        for x, y in product(range(r), repeat=2):
            z, w = a*x + b*y, c*x + e*y
            zero += z % r == w % r == 0
            if rank_test and (x*w-y*z) % r == 0:
                quadratic += 1
                primitive += gcd(x, y, p) == 1
        P[j] = F(quadratic, r*r)
        L[j] = F(primitive, r-r//p)
        kappa[j] = F(zero, r*r)
        K[j] = (p*kappa[j]-kappa[j-1])/(p-1)
    rhs = K[d]
    t = valuation(fdet, p)
    if t <= 2*d-2:
        rhs += F(1, p**(2*d-1-t))*K[max(t-d+1, 0)]
    assert rhs == target, ("M35", p, d, a, b, c, e, rhs, target)
    if rank_test:
        assert (p*P[d]-P[d-2])/(p-1) == target
        assert L[d]/q-P[d-2]/p == target
        assert L[d]-(p-1)*sum(L[j] for j in range(d-2, 0, -2)) \
            -(1 if d % 2 else p) == q*target
    return int(rank_test)


def finite_matrix_tests():
    count, count_rank = 0, 0
    for p, d in [(2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (5, 1), (7, 1)]:
        for z in product(range(p**d), repeat=4):
            count_rank += check_matrix(p, d, *z, True)
            count += 1
    print("M35 all matrices", count, "M34 rank conditions", count_rank)
    extra = 0
    for p, d in [(2, 4), (2, 5), (3, 3), (5, 2), (7, 2)]:
        for j in range(d+1):
            t = p**j
            for x, y in [(1, 0), (0, 1), (1, 1), (p, 1), (1, p)]:
                extra += check_matrix(p, d, -t*x*y, t*x*x, -t*y*y, t*x*y, True)
    print("M34 and M35 extra rank-one matrices", extra)


def off_diagonal_tests():
    count, both, fake = 0, 0, 0
    for m, u, s, v in product(range(1, 6), range(-2, 3),
                              range(1, 6), range(1, 6)):
        if gcd(m, u) > 1 or gcd(s, v) > 1:
            continue
        n = m*v-u*s
        if n <= 0:
            continue
        for e in divisors(n):
            N = n//e
            X, Y, L = F(-u*s, e), F(-u*v, e), F(m*s, e)
            assert (e == 1) == (L.denominator == Y.denominator == 1)
            for t, h in product([1, 2, 3, 4, 5, -2, -3], range(-3, 4)):
                if gcd(h, t) != 1:
                    continue
                L1 = h*h*L+h*t*(N-2*X)-t*t*Y
                W = t*X-h*L
                assert W*(W-N*t) == L*L1
                if L.denominator == L1.denominator == 1:
                    assert W.denominator == 1 and t*t % e == 0
                    assert ((h*t*N-h*h*L-2*h*W-L1) % (t*t) == 0) == (e == 1)
                    both += 1
                    fake += int(e != 1)
                count += 1
    print("M36 candidate frames", count, "integral lower entries", both,
          "nonintegral matrix among them", fake)


def projection_tests():
    small = primes(100)
    assert len(small) == 25
    assert F(21, 20)**100 > 100
    a = lambda p: (1 + F(21*p, 20))/p**3
    b = lambda p: F(p*p+1, p*p-1)
    P = prod(1+b(p)*a(p) for p in small)
    Q = prod(1-a(p) for p in small)
    assert P < F(22, 10) and Q > F(46, 100)
    assert F(102, 99)*F(21, 20)/100 < F(11, 1000)
    upper = (F(22, 10)/F(989, 1000) - F(46, 100)*F(989, 1000))/2
    assert upper < F(9, 10)
    print("M37 finite Euler bounds", float(P), float(Q), "infinite upper", float(upper))
    ps = primes(500)
    mu = {n: (0 if any(n % (p*p) == 0 for p in ps) else
              (-1)**sum(n % p == 0 for p in ps)) for n in range(1, 501)}
    G = {n: n**3*prod(F(p*p-1, p*p) for p in ps if n % p == 0)
         for n in range(1, 501)}
    count = 0
    for D in range(1, 501):
        for d in divisors(D):
            if mu[d] == 0:
                continue
            rhs = prod(F(p*p, p*p-1) for p in ps if d % p == 0)
            rhs *= sum(F(mu[m], m*m) for m in divisors(d) if D % (d*m) == 0)
            assert F(G[D//d], G[D]) == F(rhs, d**3)
            count += 1
    print("M37 projection ratios", count)


if __name__ == "__main__":
    check_four_steps()
    finite_matrix_tests()
    off_diagonal_tests()
    projection_tests()
