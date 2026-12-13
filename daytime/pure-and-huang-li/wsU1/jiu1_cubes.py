"""Bounded perturbations on composites only. No LP and no random seed."""
from collections import Counter
import math

import numpy as np

from jiu1_verify import sieve, factor_data


def prime_factors(n, first):
    factors = []
    while n > 1:
        q = int(first[n]) or n
        factors.append(q)
        n //= q
    return factors


def partners(prime, W, N):
    other = np.zeros(N, dtype=np.int32)
    pending = {}
    for p in np.flatnonzero(prime[:N]).tolist():
        if math.gcd(p, W) != 1:
            continue
        if p % W in pending:
            q = pending.pop(p % W)
            other[p], other[q] = q, p
        else:
            pending[p % W] = p
    return other


def find_cube(n, N, D, W, other, first, prohibited):
    if n <= D or prohibited[n]:
        return None
    fs = prime_factors(n, first)
    if len(set(fs)) < 2:
        return None
    pairs = [(p, int(other[p])) for p in fs if other[p]]
    keys = Counter(min(p, q) for p, q in pairs)
    axes = sorted(((p, q) for p, q in pairs if keys[min(p,q)] == 1),
                  key=lambda t: -min(t))
    prod = 1
    points = [(n, 1)]
    for p, q in axes:
        new_points = []
        for a, sign in points:
            x = (a//p)*q
            if x >= N or x <= D or prohibited[x]:
                return None
            new_points.append((x, -sign))
        points += new_points
        prod *= min(p,q)
        if prod > D:
            return points
    return None


def audit(N, D, W, offsets, cubes, prime, first):
    seen = np.zeros(N, dtype=np.int8)
    # For each (residue, exponent pattern), enumerate every possible
    # nonzero row by the actual divisors of each changed integer.
    rows = Counter()
    counts = Counter()
    for cube in cubes:
        counts[len(cube).bit_length()-1] += 1
        for n, sign in cube:
            assert seen[n] == 0
            seen[n] = sign
            facts = Counter(prime_factors(n,first))
            assert len(facts) >= 2 and all(prime[p] for p in facts)
            profile = tuple(sorted(facts.values()))
            ds = [1]
            for p, exponent in facts.items():
                old = ds[:]
                for j in range(1, exponent+1):
                    ds.extend(x*p**j for x in old if x*p**j <= D)
            for d in ds:
                rows[d, n % W, profile] += sign
    assert not any(rows.values())
    support = np.flatnonzero(seen)
    assert not prime[support].any()
    changes = {}
    for delta in [0]+list(offsets):
        q = N+delta-support
        hit = (q > 1) & prime[np.maximum(q,0)]
        changes[str(delta)] = int(seen[support[hit]].sum())
        assert int(hit.sum()) == (len(cubes) if delta == 0 else 0)
    assert changes['0'] == len(cubes)
    return dict(cubes=len(cubes), points=len(support), dimensions=dict(sorted(counts.items())),
                rows_touched=len(rows), worst_row_error=0, dot_products=changes)


def experiment(N, D, W, offsets, verify=True):
    prime = sieve(N+max([0]+list(offsets)))
    first = factor_data(N,prime)
    other = partners(prime,W,N)
    target = prime[N:0:-1]
    banned = np.zeros(N,dtype=bool)
    for k in offsets:
        end = min(N, N+k)
        banned[:end] |= prime[N+k:N+k-end:-1]
    R = int((prime[:N] & target).sum())
    cubes = []
    off = banned | target
    for n in np.flatnonzero(target & ~banned & ~prime[:N]).tolist():
        if n <= D:
            continue
        # The anchor itself is a hit. Only its replacements must avoid it.
        off[n] = False
        cube = find_cube(n, N, D, W, other, first, off)
        off[n] = True
        if cube:
            cubes.append(cube)
    result = dict(N=N, D=D, W=W, offsets=offsets, true_pairs=R,
                  available=len(cubes), exponent=math.log(D,N))
    if verify:
        result['audit'] = audit(N,D,W,offsets,cubes[:R],prime,first)
        result['signed_sum_after'] = R-result['audit']['dot_products']['0']
        assert result['signed_sum_after'] == 0
    return result


def sieve_moments(N):
    # Only odd n in [3,N-3]. A prime itself is never a proper divisor.
    prime = sieve(N)
    z = np.zeros(N, dtype=np.uint8)
    for p in np.flatnonzero(prime[:math.isqrt(N)+1]).tolist():
        z[2*p::p] += 1
    left = z[3:N-2:2]
    freq = np.bincount(left+left[::-1]).tolist()
    R = int((prime[3:N-2:2] & prime[N-3:2:-2]).sum())
    assert freq[0] == R
    moments = [sum(t*math.comb(j,k) for j,t in enumerate(freq))
               for k in range(len(freq)+1)]
    rows = []
    for k in range(1,len(freq)+1,2):
        lower = sum((-1)**i*moments[i] for i in range(k+1))
        tail = sum(t*math.comb(j-1,k) for j,t in enumerate(freq) if j)
        assert lower+tail == R
        rows.append(dict(K=k, lower=lower, tail=tail))
    return dict(N=N, true_pairs=R, frequency=freq, moments=moments, odd=rows)


if __name__ == '__main__':
    import json
    tests = [(10**6,300000,2,[]), (10**6,20000,30,[-2,2]),
             (10**7,3500000,2,[]), (10**7,400000,30,[-2,2])]
    print(json.dumps(dict(cubes=[experiment(*args) for args in tests],
                          sieve=[sieve_moments(N) for N in (10**6,10**7)]), indent=2))
