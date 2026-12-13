"""M15 恒等式的有理数回归测试。以正整数长度代替 log p。"""
from fractions import Fraction as Q
from functools import cache
from itertools import product, combinations_with_replacement
from math import factorial, prod


@cache
def box(parts, u):
    if len(parts) == 1:
        return Q(int(u == 0 or u == parts[0]), 2) + int(0 < u < parts[0])
    ans = Q(0)
    for selected in product(range(2), repeat=len(parts)):
        val = u - sum(p * b for p, b in zip(parts, selected))
        if val > 0:
            ans += (-1) ** sum(selected) * Q(val) ** (len(parts) - 1)
    return ans / factorial(len(parts) - 1)


@cache
def dvalue(exps, z):
    return prod(prod(z + i for i in range(e)) / Q(factorial(e)) for e in exps)


def check(lengths, exps):
    def weight(r):
        return sum(a * b for a, b in zip(lengths, r))

    def sub(r, q):
        return tuple(a - b for a, b in zip(r, q))

    divisors = tuple(product(*(range(a + 1) for a in exps)))

    def powers(r):
        for i, e in enumerate(r):
            for j in range(1, e + 1):
                q = tuple(j if k == i else 0 for k in range(len(r)))
                yield q, lengths[i], j

    @cache
    def tuples(r):
        if not any(r):
            return [((), Q(1))]
        return [
            ((weight(q),) + parts, wt / j)
            for q, _, j in powers(r)
            for parts, wt in tuples(sub(r, q))
        ]

    A = Q(5, 2)

    @cache
    def val(r, u):
        return sum(
            wt * box(parts, u) / (len(parts) * A ** (len(parts) - 1))
            for parts, wt in tuples(r)
            if parts
        )

    def detector(u):
        return val(exps, u) - sum(
            x * val(sub(exps, q), u) / A for q, x, j in powers(exps)
        )

    def endpoint(r):
        if sum(e > 0 for e in r) == 1:
            return Q(1, sum(r))
        return 0

    full = weight(exps)
    lam = endpoint(exps) * full
    count = 0
    for i in range(1, 2 * full):
        u = Q(i, 2)
        T = full - u
        z = T / A
        direct = detector(u)
        assert u * direct + T * detector(T) == lam
        assert (direct - Q(lam, full)) * (u - T) >= 0
        other = Q(0)
        col = Q(0)
        lhs = Q(0)
        for r in divisors:
            rem = sub(exps, r)
            y = (T - weight(r)) / A
            if y > 0:
                lhs += y * dvalue(r, z) * val(rem, u)
                temp = dvalue(rem, y) * dvalue(r, -y)
                other += temp / y
                col += temp / y**2
            elif not y:
                col -= Q(endpoint(r) * endpoint(rem), 2)
        assert lhs == dvalue(exps, z)
        assert other == val(exps, u)
        assert col * z == direct
        count += 1
    return count


if __name__ == "__main__":
    tests = 0
    rows = 0
    for j in range(1, 6):
        for x in combinations_with_replacement(range(1, 5), j):
            for exps in product(range(1, 4), repeat=j):
                if sum(exps) <= 5:
                    tests += check(x, exps)
                    rows += 1
    print("M15 checked (93), (94), (99), (103) exactly")
    print("length and exponent lists:", rows)
    print("time splits including endpoints:", tests)
