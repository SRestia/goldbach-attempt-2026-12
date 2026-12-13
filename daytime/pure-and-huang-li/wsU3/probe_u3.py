"""Ji-Lab U3. Run with python -I -S -B probe_u3.py. Standard library only.

For even N the left candidates are all primes p<N.  Exclude the trivial
complements 1 and N-2 only in the random part.  Test probabilities for
several alternative weights, using the SAME batches throughout each row.
"""
from bisect import bisect_right
from collections import Counter
from functools import lru_cache
from math import ceil, exp, gcd, isqrt, log
from random import Random


def primes_to(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[:2] = b'\0\0'
    for j in range(2, isqrt(n) + 1):
        if sieve[j]:
            sieve[j*j::j] = bytes((n - j*j)//j + 1)
    return [j for j, b in enumerate(sieve) if b]


@lru_cache(None)
def factors(n):
    out = []
    t = n
    j = 2
    while j*j <= t:
        if t % j == 0:
            out.append(j)
            while t % j == 0:
                t //= j
        j += 1 if j == 2 else 2
    if t > 1:
        out.append(t)
    return tuple(out)


def simple_bit(m, ell):
    if m == 1 or m % 2 == 0:
        return False
    if m % ell == 0:
        return True
    return sum(pow(ell, (q - 1)//2, q) != 1 for q in factors(m)) % 2 == 0


def direct_sign(m, a):
    # Actual permutation on nongenerators of squarefree additive order.
    if gcd(m, a) != 1:
        return 1
    orders = [m // gcd(i, m) for i in range(m)]
    points = {i for i, d in enumerate(orders)
              if d < m and all(d % (q*q) for q in factors(d))}
    sign = 1
    while points:
        t = points.pop()
        j = (t*a) % m
        while j != t:
            sign *= -1
            points.remove(j)
            j = (j*a) % m
    return sign


def check_identities():
    count = 0
    for m in range(3, 202, 2):
        for a in range(1, m):
            expected = 1
            if gcd(m, a) == 1 and factors(m) != (m,):
                for q in factors(m):
                    if pow(a, (q - 1)//2, q) != 1:
                        expected = -expected
            assert direct_sign(m, a) == expected
            count += 1
    return count


def coverage_example():
    # All odd composite, d=4, M=15, k=3. Check every ordered triple of
    # primes in the pool through their distinct per-row acceptance masks.
    bricks = [3*5, 7*11, 13*17, 19*23]
    ms = [1]
    for b in bricks:
        ms += [v*b for v in ms]
    ms = ms[1:]
    masks = {sum(1 << i for i, m in enumerate(ms) if simple_bit(m, ell))
             for ell in primes_to(1000)}
    assert all(x & y & z for x in masks for y in masks for z in masks)
    assert all(any(not (x >> i & 1) for x in masks) for i in range(len(ms)))
    return len(masks), len(masks)**3


def subline():
    n = 255854
    ms = [1]
    for b in (15, 91, 187):
        ms += [v*b for v in ms]
    ms = ms[1:]
    ps = [n-m for m in ms]
    assert set(ps) <= set(primes_to(n))
    assert all(factors(m) != (m,) for m in ms)
    # A superset of all single-probe patterns: each brick gives 0,+1,-1.
    # A zero in the selected subset means automatic acceptance.
    masks = set()
    from itertools import product
    for signs in product((-1, 0, 1), repeat=3):
        mask = 0
        for s in range(1, 8):
            v = 1
            for j in range(3):
                if s >> j & 1:
                    v *= signs[j]
            if v != -1:
                mask |= 1 << (s - 1)
        masks.add(mask)
    assert all(a & b for a in masks for b in masks)
    assert all(any(not simple_bit(m, ell) for ell in primes_to(100)) for m in ms)
    return n, ms, ps, len(masks)**2


def prepare(n):
    ps = primes_to(n - 1)
    known = set(ps)
    # Three union events. All baseline Jacobi rows, strict composites
    # (the signed cancellation model), or the deleted large-end model.
    ms = [n-p for p in ps if p != 2 and n-p >= 3]
    genuine = [m for m in ms if m in known]
    removed = {max(m, n-m) for m in genuine}
    signed = [m for m in ms if m not in known]
    deleted = [m for m in ms if n-m not in removed]
    # For the signed example assign -1 to this many composites and
    # keep all primes. It illustrates cancellation only, no level claim.
    assert len(signed) >= len(genuine)
    assert all(m not in known or m in removed for m in deleted)
    y = ceil(log(n))**6
    ells = primes_to(y - 1)
    cumul = []
    mass = 0
    for ell in ells:
        mass += y - ell
        cumul.append(mass)
    return (len(ps), len(ps).bit_length()-1, y, len(genuine),
            [ms, signed, deleted], ells, cumul)


def exact(n):
    M, k, y, r, groups, ells, cumul = prepare(n)
    ms = groups[0]
    one = Counter()
    for ell in ells:
        mask = sum(1 << i for i, m in enumerate(ms) if simple_bit(m, ell))
        one[mask] += y - ell
    dist = {(1 << len(ms))-1: 1}
    for _ in range(k):
        nxt = Counter()
        for a, x in dist.items():
            for b, v in one.items():
                nxt[a & b] += x*v
        dist = nxt
    denom = cumul[-1]**k
    assert sum(dist.values()) == denom
    num = []
    for rows in groups:
        sel = sum(1 << ms.index(m) for m in rows)
        num.append(sum(v for s, v in dist.items() if not s & sel))
    return n, M, k, r, denom, num


def simulate(n, batches, observe=None):
    M, k, y, r, groups, ells, cumul = prepare(n)
    gen = Random(313805 + n)
    B = 8 * ((batches + 7)//8)
    allbits = (1 << B) - 1
    sampled = [ells[bisect_right(cumul, gen.randrange(cumul[-1]))]
               for _ in range(B*k)]
    # Compact bit arrays for nonresidues and for primes dividing m.
    used = {q for m in groups[0] for q in factors(m)}
    zeros = {q: bytearray(len(sampled)//8) for q in used}
    masks = (1, 2, 4, 8, 16, 32, 64, 128)
    for i, ell in enumerate(sampled):
        if ell in used:
            zeros[ell][i//8] |= masks[i % 8]
    table = {}
    for q in used:
        neg = bytearray([1])*q
        neg[0] = 0
        for j in range(1, (q+1)//2):
            neg[(j*j) % q] = 0
        # Each sampled value indexes an entry of a quadratic residue table.
        raw = bytes(neg[ell % q] for ell in sampled)
        v = int.from_bytes(raw, 'little')
        # Pack 8 bytes with low bits into 1 byte per group.
        width = len(sampled)
        for shift in (7, 14, 28):
            group = (shift//7)*2
            keep = int.from_bytes(((1 << group)-1).to_bytes(group, 'little')
                                  * (width//group), 'little')
            v = (v | (v >> shift)) & keep
        bits = int.from_bytes(v.to_bytes(width, 'little')[::8], 'little')
        table[q] = (bits, int.from_bytes(zeros[q], 'little'))
    hits = {}
    for m in groups[0]:
        bad = div = 0
        for q in factors(m):
            bad ^= table[q][0]
            div |= table[q][1]
        bad &= ~div
        hit = allbits
        for j in range(k):
            hit &= ~(bad >> (B*j))
        hits[m] = hit
    for m in groups[0][:80]:
        for b in (0, 5, B//2, B-1):
            assert (hits[m] >> b) & 1 == int(all(
                simple_bit(m, sampled[j*B + b]) for j in range(k)))
    ans = []
    for group in groups:
        union = 0
        for m in group:
            union |= hits[m]
        u = len({factors(m) for m in group})
        ans.extend((u, B - union.bit_count(), f'{exp(-u/2**k):.6f}'))
    if observe:
        observe(n, M, k, y, r, B, groups, hits, ells, cumul)
    return (n, M, k, y, r, B, *ans)


if __name__ == '__main__':
    print('Direct sign checks:', check_identities(), flush=True)
    print('Composite family masks, triples:', coverage_example(), flush=True)
    print('Actual subline N, m, p, two-probe mask pairs:', subline(), flush=True)
    print('Exact N,M,k,R,denom,[empty_all,empty_signed,empty_deleted]')
    for n in (28, 38, 52):
        print(exact(n), flush=True)
    print('N M k Y R B   u_all empty_all poi_all   u_sig empty_sig poi_sig   u_del empty_del poi_del')
    for n in (128, 256, 512, 1024, 2048, 3642, 4096, 8160, 8192, 16384, 32768):
        print(*simulate(n, 16384), flush=True)
