"""Deterministic checks for the Goldbach experiments. Run with python -B.

Only stdout is used. The divisor and permutation checks are integer exact.
The moment scan uses floating point and a separate direct check at its minimum.
"""
import itertools
import json
import math
from collections import Counter, defaultdict

import numpy as np


def sieve(limit):
    prime = np.ones(limit + 1, dtype=bool)
    prime[:2] = False
    for d in range(2, math.isqrt(limit) + 1):
        if prime[d]:
            prime[d*d::d] = False
    return prime


def factor_data(limit, prime):
    first = np.zeros(limit + 1, dtype=np.int32)
    for r in reversed(np.flatnonzero(prime[:math.isqrt(limit)+1])):
        first[r*r::r] = r
    return first


def classify(N, prime, first):
    """For each n=N-p, find its largest prime t and cofactor m."""
    points = []
    for p in np.flatnonzero(prime[:N]).tolist():
        n = N-p
        if n < 2 or prime[n]:
            continue
        t = n
        while first[t]:
            t //= int(first[t])
        m = n//t
        r = int(first[m]) or m
        points.append((n, m, t, r))
    return points


def replace(N, D, extra, prime, first, points):
    assert D >= math.isqrt(N)
    orig = prime[N:0:-1].astype(np.int16)
    orig[0] = 0
    P = np.flatnonzero((orig > 0) & prime[:N]).tolist()
    G = sum(n > D for n in P)
    bins = defaultdict(list)
    for n, m, t, r in points:
        if t > D:
            bins[m].append(n)
    space = {u: len(v)*extra for u, v in bins.items()}
    groups = [[], [], []]
    for n, m, t, r in points:
        if t > D:
            continue
        if m > D:
            s = m//r
            if r < s < t and prime[s] and all(x in bins for x in (r,s,t)):
                groups[0].append((n, (r, s, t)))
        elif m != t and r*t > D and m in bins and t in bins:
            groups[1 + int(prime[m])].append((n, (m,t)))
    w = orig.copy()
    w[P] = 0
    def add(u):
        assert space[u] > 0
        w[bins[u][(space[u]-1)//extra]] += 1
        space[u] -= 1
    for n in P:
        if n <= D:
            if not space.get(n, 0):
                return None
            add(n)
    used = [0, 0, 0]
    need = G
    for j, group in enumerate(groups):
        for n, labels in group:
            cost = len(labels)-1
            if need >= cost and all(space[u] for u in labels):
                w[n] -= 1
                for u in labels:
                    add(u)
                used[j] += 1
                need -= cost
    if need:
        return None
    assert w.min() == 0 and w.max() <= 1 + extra
    assert not np.any(w[orig == 0]) and not np.any(w[prime[:N]])
    diff = w - orig
    worst = max(abs(int(diff[d::d].sum(dtype=np.int64))) for d in range(1,D+1))
    assert worst == 0 and w.sum() == orig.sum()
    return dict(N=N, D=D, exponent=math.log(D,N), original_pairs=len(P),
                large_primes=G, available=list(map(len,groups)), used=used,
                count_by_positive_weight=np.bincount(w)[1:].tolist(),
                total=int(w.sum()), prime_weight=0, max_divisor_error=worst)


def integer_shadows(N, extra, larger):
    prime = sieve(N)
    first = factor_data(N, prime)
    points = classify(N, prime, first)
    D = math.isqrt(N)
    out = [replace(N, d, extra, prime, first, points) for d in (D, larger)]
    assert all(out)
    return out


def moment_scan(limit):
    prime = sieve(limit)
    first = factor_data(limit, prime)
    a = prime.astype(float)
    i = np.flatnonzero(first)
    r = first[i]
    s = i//r
    valid = prime[s] & (r < s)
    j = i[valid]
    t = np.log(r[valid].astype(float))/np.log(j.astype(float))
    a[j] = 2*t*(1-t)
    length = 1 << (2*limit).bit_length()
    def ft(x):
        return np.fft.rfft(x, n=length)
    def even(x):
        return np.fft.irfft(x, n=length)[4:limit+1:2]
    f = ft(a*a)
    scores = even(f*f-4*ft(a*a*(1-a))*ft(a))
    pairs = np.rint(even(ft(prime)**2)).astype(int)
    assert np.all(pairs > 0)
    j = int(np.argmin(scores/pairs))
    def direct(n):
        # Recompute A independently in scalar double precision.
        def val(i):
            if prime[i]:
                return 1.
            r = int(first[i])
            if r and r*r < i and prime[i//r]:
                return 2*math.log(r)*math.log(i//r)/math.log(i)**2
            return 0.
        v = [val(i) for i in range(2,n-1)]
        m22 = math.fsum((x*y)**2 for x,y in zip(v,reversed(v)))
        penalty = 4*math.fsum(x*x*(1-x)*y for x,y in zip(v,reversed(v)))
        count = int((prime[2:n-1] & prime[n-2:1:-1]).sum())
        idx = (n-4)//2
        assert count == pairs[idx] and abs(m22-penalty-scores[idx]) < 1e-6
        return dict(N=n, pairs=count, M22=m22, penalty=penalty,
                    score=m22-penalty, ratio=(m22-penalty)/count)
    return dict(limit=limit, nonpositive=int((scores <= 0).sum()),
                minimum_ratio=direct(4+2*j), endpoint=direct(limit))


def cycles(perm):
    unseen = set(range(len(perm)))
    out = []
    while unseen:
        i = min(unseen)
        c = []
        while i in unseen:
            unseen.remove(i)
            c.append(i)
            i = perm[i]
        out.append(tuple(c))
    return tuple(out)


def signed_shadow():
    N, a, m, base = 30_000_000_002, 3, 5, 80
    trial = np.flatnonzero(sieve(math.isqrt(N))).tolist()
    def isprime(n):
        assert 1 < n < N
        for d in trial:
            if d*d > n:
                break
            if n % d == 0:
                return False
        return True
    configs = [cycles(p) for p in itertools.permutations(range(m))]
    target = (tuple(range(m)),)
    labels = sorted(set(itertools.chain.from_iterable(configs)), key=lambda c: (len(c),c))
    assigned = {}
    for c in labels:
        pending = [v for v in configs if c in v and all(b in assigned or b == c for b in v)]
        tests = [(a*math.prod(assigned[b] for b in v if b != c), v == target) for v in pending]
        for q in itertools.count(base**len(c)+1, 2):
            if q not in assigned.values() and isprime(q) and all(
                    1 < N-k*q and isprime(N-k*q) == goal for k, goal in tests):
                assigned[c] = q
                break
    D = min(math.prod(assigned[c] for c in v) //
            max([1]+[assigned[c] for c in v if len(c) == 1]) for v in configs) - 1
    totals = Counter()
    hit = []
    support = set()
    for v in configs:
        factors = [a]+[assigned[c] for c in v]
        n = math.prod(factors)
        assert len(set(factors)) == len(factors) and n not in support and n < N
        support.add(n)
        sign = (-1)**(len(v)-1)
        ds = [1]
        for q in factors:
            ds += [d*q for d in ds if d*q <= D]
        for d in ds:
            totals[d] += sign
        if isprime(N-n):
            hit.append((n,N-n,sign))
    assert len(hit) == 1 and hit[0][2] == 1 and not any(totals.values())
    return dict(N=N, D=D, exponent=math.log(D,N), support=len(support),
                min_n=min(support), max_n=max(support), hit=hit,
                distinct_divisors_checked=len(totals), max_divisor_error=0,
                cycle_primes_in_length_then_tuple_order=list(assigned.values()))


if __name__ == '__main__':
    result = dict(signed=signed_shadow(), moments=moment_scan(10**6),
                  integer=integer_shadows(200048,10,500)+integer_shadows(400024,10,711)
                  +integer_shadows(10**6,5,1008)+integer_shadows(10**7,4,3190))
    print(json.dumps(result, ensure_ascii=True, indent=2))
