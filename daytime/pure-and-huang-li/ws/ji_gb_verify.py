"""Exact, standard-library verification. Run with Python -B ji_gb_verify.py."""
from collections import Counter, defaultdict
from itertools import combinations
from math import factorial, isqrt, prod
from pathlib import Path
from random import Random
import json

if not __debug__:
    raise RuntimeError("Run without -O so that assertions are checked.")


def prime_table(limit):
    mark = bytearray([1])*(limit+1)
    mark[0] = mark[1] = 0
    for p in range(2, isqrt(limit)+1):
        if mark[p]:
            for n in range(p*p, limit+1, p):
                mark[n] = 0
    return mark


def verify_global():
    data = json.loads(Path(__file__).with_name("ji_gb_certificates.json")
                      .read_text(encoding="utf-8"))
    N = data["N"]
    assert N == 262144
    assert [c["D"] for c in data["cases"]] == [650, 651]
    mark = prime_table(N)
    B = [N-p for p in range(2, N) if mark[p]]
    assert min(B) > 1
    print("N", N, "prime rows", len(B), "true ordered pairs", sum(mark[b] for b in B))
    for case in data["cases"]:
        D, L, x = (case[k] for k in ("D", "denominator", "numerators_in_prime_order"))
        assert type(L) is int and L > 0 and len(x) == len(B)
        assert all(type(v) is int and 0 <= v <= 2*L for v in x)
        mass = sum(v for v, b in zip(x, B) if mark[b])
        assert mass == (0 if D == 650 else 6)*L
        diff = [0]*(N+1)
        for b, v in zip(B, x):
            diff[b] = v-L
        assert all(sum(diff[d::d]) == 0 for d in range(1, D+1))
        print("D", D, "denominator", L, "pair mass", mass//L, "zero weights", x.count(0),
              "weights 2", x.count(2*L), "residual at 651", sum(diff[651::651]), "/", L)
        if D == 650:
            continue
        y = case["dual_in_divisor_order"]
        assert len(y) == D and all(type(v) is int for v in y)
        active = [(i+1, v) for i, v in enumerate(y) if v]
        scores = [sum(v for d, v in active if b % d == 0) for b in B]
        assert max(s for s, b in zip(scores, B) if mark[b]) <= 1
        positive = sum(max(0, s) for b, s in zip(B, scores) if not mark[b])
        assert sum(scores)-2*positive == 6
        print("dual support", len(active), "sum S", sum(scores),
              "sum positive composite S", positive, "lower bound", sum(scores)-2*positive)
        print("dual +", [d for d, v in active if v == 1])
        print("dual -", [d for d, v in active if v == -1])
        print("composite scores", sorted(Counter(s for b, s in zip(B, scores) if not mark[b]).items()))
        print("prime scores", sorted(Counter(s for b, s in zip(B, scores) if mark[b]).items()))


def verify_upper():
    data = json.loads(Path(__file__).with_name("ji_gb_certificates.json")
                      .read_text(encoding="utf-8"))["upper_primes"]
    N, D, L = (data[k] for k in ("N", "D", "denominator"))
    assert (N, D) == (1048576, 1024) and type(L) is int and L > 0
    mark = prime_table(N)
    assert not mark[N//2]
    upper = [p for p in range(N//2+1, N) if mark[p]]
    nums = data["numerators_in_prime_order"]
    assert len(nums) == len(upper)
    assert all(type(v) is int and 0 <= v <= 2*L for v in nums)
    # Only primes p > N/2 can change. No integer <= N is a proper
    # multiple of such a p, so complete multiplicativity on [1,N] follows.
    h = [L]*(N+1)
    for p, v in zip(upper, nums):
        h[p] = v
    true_count = sum(mark[a]*mark[N-a] for a in range(1, N))
    masked_count = sum(h[a]*h[N-a] for a in range(1, N) if mark[a] and mark[N-a])
    assert true_count == 8478 and masked_count == 0
    assert all(h[n] == L for n in range(1, N+1) if not mark[n])
    diff = [h[N-b]-L for b in range(N//2+1)]
    diff[0] = 0
    assert all(sum(diff[d::d]) == 0 for d in range(1, D+1))
    # Each change of h(a)h(b) has one large prime endpoint. Divisibility
    # by an index in [2,D] on that side is impossible. Thus for d,e<=D
    # both nonunit rows have zero change termwise. The remaining rows
    # are just the checked sums, doubled when d=e=1.
    print("upper N", N, "variables", len(nums), "denominator", L,
          "zero weights", nums.count(0), "weights 2", nums.count(2*L))
    print("ordered pairs", true_count, "->", masked_count, "unchanged mixed rows", D*D)
    # A different perturbation of the complement weights only. Give the
    # lower half weight 0 and the upper half weight 2 (or reverse them).
    pool = [3*q for q in range(D+1, (N//2-1)//3+1) if mark[q] and mark[N-3*q]]
    assert len(pool) == 3116
    assert all(not mark[b] and N-b > N//2 for b in pool)
    assert all([d for d in range(1, D+1) if b % d == 0] == [1, 3] for b in pool)
    half = len(pool)//2
    assert len(pool) == 2*half
    print("composite-only pool", len(pool), "range", pool[0], pool[-1],
          "change of sum of squared weights", 2*half)


def partitions(mask):
    """Set partitions. Each block is a bit mask. Least unused bit goes first."""
    if not mask:
        yield ()
        return
    bit = mask & -mask
    s = mask
    while s:
        if s & bit:
            for tail in partitions(mask ^ s):
                yield (s, *tail)
        s = (s-1) & mask


def verify_trade():
    N = 495043078530
    m = 5
    full = (1 << m)-1
    Q = [0, 179, 181, 32413, 191, 34231, 34589, 6188207, 193, 34429,
         34849, 6252769, 36979, 6598481, 6672307, 1194324317, 197, 35677,
         35447, 6382367, 36997, 6735229, 6810337, 1219077103, 38047,
         6805507, 6881951, 1231842397, 7262071, 1299899971, 1314423917,
         235281894487]
    mark = prime_table(isqrt(N))
    ps = [p for p, flag in enumerate(mark) if flag]

    def is_prime(n):
        assert 1 <= n <= N
        if n < len(mark):
            return bool(mark[n])
        for p in ps:
            if p*p > n:
                break
            if n % p == 0:
                return False
        return True

    assert len(Q) == full+1 and len(set(Q)) == len(Q)
    assert all(is_prime(q) for q in Q[1:])
    change = defaultdict(int)
    vals = {}
    den = factorial(m-1)
    for partition in partitions(full):
        b = prod(Q[s] for s in partition)
        assert b not in vals and 1 < b < N//2 and is_prime(N-b)
        assert is_prime(b) == (len(partition) == 1)
        v = (-1)**(len(partition)-1)*prod(factorial(s.bit_count()-1) for s in partition)
        vals[b] = v
        assert 0 <= den-v <= 2*den
        for k in range(len(partition)+1):
            for sub in combinations(partition, k):
                d = prod(Q[s] for s in sub)
                change[d] += v
    assert len(vals) == 52 and vals[Q[full]] == den
    assert sum(vals.values()) == 0 and sum(map(abs, vals.values())) == factorial(m)
    first = min(d for d, delta in change.items() if delta)
    assert first == min(prod(Q[s] for s in part) for i in range(m)
                        for part in partitions(full ^ (1 << i)))
    print("N", N, "distinct complements", len(vals), "interval", min(vals), max(vals))
    print("prime pair", N-Q[full], Q[full], "tested divisors", len(change))
    print("first changed d", first, "unnormalized change", change[first], "denominator", den)
    print("trade mass by sign", sum(v for v in vals.values() if v > 0), "/", den)


def verify_twist():
    N = 65536
    H = isqrt(N)
    mark = prime_table(N)
    primes = [n for n in range(N) if mark[n]]
    rng = Random(20261212)
    h = [1]*(N+1)
    for p in primes:
        q = N-p
        if p > q or not mark[q]:
            continue
        if p <= H or p == q:
            h[q] = 0
        else:
            h[p] = 2*rng.randrange(2)
            h[q] = 2-h[p]
    for p in primes:
        if h[p] != 1:
            assert p > H
            for k in range(2*p, N+1, p):
                h[k] = h[p]
    for a in range(1, N+1):
        assert all(h[a*b] == h[a]*h[b] for b in range(1, N//a+1))

    # Encode a polynomial in base 2^24. The convolution has no carries.
    assert 4*len(primes) < 2**24
    def pairs(twisted):
        coeff = bytearray(3*(N+1))
        for p in primes:
            coeff[3*p] = h[p] if twisted else 1
        square = int.from_bytes(coeff, "little")**2
        raw = square.to_bytes(3*(2*N+1), "little")
        return [int.from_bytes(raw[i:i+3], "little") for i in range(0, len(raw), 3)]

    true, masked = pairs(False), pairs(True)
    assert true[N] > 0 and masked[N] == 0
    max_other = max(abs(u-v) for i, (u, v) in enumerate(zip(true, masked)) if i != N)
    print("twist N", N, "pairs", true[N], "->", masked[N], "max other change", max_other)
    shifted = [0]+[h[a]*h[N-a]-1 for a in range(1, N)]
    corrected = [0]+[shifted[a]+mark[a]*mark[N-a] for a in range(1, N)]
    total = [0, 0]
    for d in range(1, H+1):
        for e in range(1, H//d+1):
            row = [a for a in range(d, N, d) if (N-a) % e == 0]
            total[0] += abs(sum(corrected[a] for a in row))
            total[1] += abs(sum(corrected[a] for a in row if mark[a]))
    print("unit row raw and corrected", sum(shifted), sum(corrected))
    print("sum of absolute corrected rows d*e <=", H, "kernels 1 and prime(a)", *total)


if __name__ == "__main__":
    verify_global()
    verify_upper()
    verify_trade()
    verify_twist()
    print("All integer checks passed.")
