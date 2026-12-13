"""Exact nonnegative transport with two moments for every divisor.

Run as D:/anaconda/python.exe -B check_moments.py. Only the standard library
and check_trades.py are used. The certificate uses integer arithmetic.
"""
from fractions import Fraction
from itertools import accumulate
from math import isqrt, lcm, prod, gcd

from check_trades import candidates, primes_table

SCALE = 10**18


def exact_sum(terms):
    """Balanced summation avoids repeatedly adding to one huge denominator."""
    stack = []
    for i, value in enumerate(terms, 1):
        while not i % 2:
            value += stack.pop()
            i //= 2
        stack.append(value)
    return sum(stack, Fraction(0))


def two_reciprocals(mix, hx, hy, count):
    """Three vertices enclose (0,0) iff their successive determinants
    have a common strict sign. Enclose each coordinate using exact floors.
    The barycentric coordinates are exact rational ratios of determinants.
    """
    error = Fraction(2*count, SCALE)
    vertices = []
    for u, v in zip(hx, hy):
        point = [((1-mix)*a + mix*b)/SCALE for a, b in zip(u, v)]
        vertices.append(point)
        print("reciprocal differences", [float(t) for t in point],
              "absolute error <=", float(error))
    signs = []
    for (a, b), (c, d) in zip(vertices, vertices[1:]+vertices[:1]):
        det = a*d-b*c
        bound = (abs(a)+abs(b)+abs(c)+abs(d))*error + 2*error**2
        assert abs(det) > bound
        signs.append(det > 0)
        print("signed determinant", float(det), "error <=", float(bound))
    assert len(set(signs)) == 1
    print("strict interior, both reciprocal changes exactly zero achievable")


def main(half=False):
    N, CAP = (20_084_278, 32) if half else (10_026_514, 24)
    X = N//2-1 if half else N
    D = isqrt(X)
    prime = primes_table(N)
    if half:
        assert not prime[N//2] and not prime[N-1]
    primes = [p for p in range(2, N) if prime[p]]
    support = prime[::-1][:X+1]
    support[:2] = bytes(2)
    pairs = [p for p in primes if p <= X and support[p]]
    big = [q for q in pairs if q > D]
    banks, triples, doubles = candidates(X, D, primes, support, N)
    assert all(b == sorted(b) for b in banks)
    assert all(m // r > D and prime[m // r] and support[m]
               for r, b in enumerate(banks) for m in b)
    sums = [list(accumulate(b, initial=0)) for b in banks]
    print(f"N={N} D={D} support={sum(support)} pairs={len(pairs)} "
          f"large={len(big)} large_moment={sum(big)}")

    def min_moment(r, size):
        i, j = divmod(size, CAP)
        return CAP * sums[r][i] + (j * banks[r][i] if j else 0)

    def feasible(r, size, total):
        available = CAP * len(banks[r])
        return (0 <= size <= available and min_moment(r, size) <= total
                <= CAP * sums[r][-1] - min_moment(r, available - size))

    def build(k):
        mass = [len(b) for b in banks]
        moment = [s[-1] for s in sums]
        keep = support.copy()
        for q in pairs:
            keep[q] = 0
            if q <= D:
                mass[q] += 1
                moment[q] += q
        assert all(feasible(r, a, moment[r]) for r, a in enumerate(mass))
        left = len(big)
        total = 0
        ordered = sorted(triples + doubles,
                         key=lambda x: len(x)*k*X - 10*prod(x), reverse=True)
        counts = [0, 0, 0]
        for parts in ordered:
            t = prod(parts)
            value = len(parts) - 1
            if value <= left and all(feasible(r, mass[r]+1, moment[r]+t)
                                     for r in parts):
                assert keep[t] == 1
                keep[t] = 0
                for r in parts:
                    mass[r] += 1
                    moment[r] += t
                left -= value
                total += value * t
                counts[value] += 1
            if not left:
                break
        assert left == 0

        # Two possible reconstructions of every bank. In each case check
        # integer numerators before replacing the bank by its two sums.
        common = [1, 1]
        harmonic = [[], []]
        sums_h = [[0, 0] for _ in range(3)]
        for r, b in enumerate(banks):
            if not b:
                assert mass[r] == moment[r] == 0
                continue
            # Put CAP slots at each m. Slide a window of mass[r] slots from
            # left to right. Window moment is nondecreasing.
            def window(j):
                return min_moment(r, j+mass[r]) - min_moment(r, j)

            def fill(j):
                return [max(0, min(j+mass[r], CAP*(i+1))-max(j, CAP*i))
                        for i in range(len(b))]

            last = CAP*len(b)-mass[r]
            left, right = 0, last
            while right-left > 1:
                mid = (left+right)//2
                if window(mid) <= moment[r]:
                    left = mid
                else:
                    right = mid
            for version, (i, j) in enumerate(((0, last), (left, right))):
                low, high = fill(i), fill(j)
                lo, hi = window(i), window(j)
                mix = Fraction(moment[r]-lo, hi-lo) if hi > lo else Fraction(0)
                a, h = mix.numerator, mix.denominator
                common[version] = lcm(common[version], h)
                nums = [(h-a)*x + a*y for x, y in zip(low, high)]
                assert min(nums) >= 0 and max(nums) <= CAP*h
                assert sum(nums) == mass[r]*h
                assert sum(x*y for x, y in zip(b, nums)) == moment[r]*h
                if half:
                    t0 = sum(SCALE*x//(m*h) for x, m in zip(nums, b))
                    t1 = sum(SCALE*x//((N-m)*h) for x, m in zip(nums, b))
                    # Third vertex uses the central filling at r=3,
                    # and the two extreme fillings at every other r.
                    for v in (version, 2) if (r == 3) == (version == 1) else (version,):
                        sums_h[v][0] += t0
                        sums_h[v][1] += t1
                else:
                    harmonic[version].append(exact_sum(Fraction(x, y*h)
                                                      for x, y in zip(nums, b) if x))
            for m in b:
                assert keep[m] and not prime[m] and support[m]
                keep[m] = 0

        assert all(keep[p] == 0 for p in primes if p <= X)
        # Compare with the original at EVERY divisor, using signed integer
        # differences. In a bank m=r*P with P>D, d|m iff d|r for d<=D.
        deleted = [N-p for p in primes if N-p <= X and support[N-p] and not keep[N-p]]
        assert len(deleted) == sum(support) - sum(keep)
        change = [0] * (D+1)
        shift = [0] * (D+1)
        changes = bytearray(X+1)
        for m in deleted:
            changes[m] = 1
        for d in range(1, D+1):
            cells = changes[d::d]
            change[d] = sum(mass[d::d]) - sum(cells)
            shift[d] = sum(moment[d::d]) - d * sum(i for i, flag in
                                                    enumerate(cells, 1) if flag)
        assert not any(change) and not any(shift[2:])
        assert shift[1] == total - sum(big)
        print(f"k={k} triples={counts[2]} doubles={counts[1]} shift={shift[1]}")
        if half:
            loss0 = sum(SCALE//m for m in deleted)
            loss1 = sum(SCALE//(N-m) for m in deleted)
            return shift[1], common, [(u-loss0, v-loss1) for u, v in sums_h]
        loss = exact_sum(Fraction(1, m) for m in deleted)
        return shift[1], common, [exact_sum(terms)-loss for terms in harmonic]

    a, x, hx = build(7)
    b, y, hy = build(10)
    mix = Fraction(-a, b-a)
    assert a < 0 < b and (1-mix)*a + mix*b == 0
    denom = [lcm(u, v) * mix.denominator for u, v in zip(x, y)]
    high = [N-q for q in pairs] if half else [q for q in pairs if 2*q >= N]
    product = prod(high)
    print(f"weight_of_second={mix} max_bound={CAP} residual=0 "
          f"verified_moments={2*D} mismatches=0")
    print(f"high_primes={len(high)} product_bits={product.bit_length()}")
    if half:
        print(f"two-sided count and first-moment entries={2*D*D}")
        two_reciprocals(mix, hx, hy, sum(support))
        return
    diffs = [(1-mix)*u + mix*v for u, v in zip(hx, hy)]
    for bound, delta in zip(denom, diffs):
        print(f"common_denominator_bits={bound.bit_length()} "
              f"gcd={gcd(bound, product)} H_change={float(delta):.12f}")
        assert gcd(bound, product) == 1
        assert delta.denominator % product == 0
    assert diffs[0] > 0 > diffs[1]
    z = diffs[0] / (diffs[0]-diffs[1])
    assert 0 < z < 1 and (1-z)*diffs[0]+z*diffs[1] == 0
    assert z.denominator % product == 0
    print(f"second_mixture={float(z):.12f} exact_H_change=0 "
          f"mixture_denominator_bits={z.denominator.bit_length()} "
          f"final_common_denominator_bound_bits="
          f"{(lcm(*denom)*z.denominator).bit_length()}")


if __name__ == "__main__":
    main(half=True)
    main()
