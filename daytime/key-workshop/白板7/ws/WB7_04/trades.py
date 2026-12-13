"""Exact finite checks of the divisor moments. All pairs are ordered."""
import os
os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"
from collections import Counter
from math import isqrt
import numpy as np


def tables(n):
    a = np.arange(n+1, dtype=np.int32)
    sp = a.copy()
    for p in range(2, isqrt(n)+1):
        if sp[p] == p:
            part = sp[p*p::p]
            np.minimum(part, p, out=part)
    lp = sp.copy()
    j = a[2:]
    j = j[sp[j] < j]
    # Strip each smallest prime until only the largest remains.
    k = j
    while len(j):
        k = k//sp[k]
        lp[j] = sp[k]
        keep = k != sp[k]
        j, k = j[keep], k[keep]
    return a, sp, lp


def exact_exponent(n, num, den):
    b = int(n**(num/den))
    while (b+1)**den <= n**num:
        b += 1
    while b**den > n**num:
        b -= 1
    return b


def divisors(n, sp):
    a = [1]
    while n > 1:
        p, q = int(sp[n]), 1
        base = a[:]
        while n % p == 0:
            n //= p
            q *= p
            a.extend(q*x for x in base)
    return a


def all_moments(n, D, sp, lp, weights, ordinary):
    # Direct, independent check of the raw divisor tests for the smaller cases.
    def div(x):
        if not ordinary and sp[x] == x:
            return (1,)
        return divisors(x, sp)
    base, change = Counter(), Counter()
    for i in range(2, n-1):
        ds, es = div(i), div(n-i)
        for d in ds:
            for e in es:
                if int(lp[d])*int(lp[e]) <= D:
                    base[d, e] += 1
                    change[d, e] += int(weights[i-2])-1
    assert all(v == 0 for v in change.values())
    return len(base)


def distribute(h, indices, demand, weights, reflected):
    # Assign each unit to a real representative, cycling over each pool.
    starts = np.argsort(h[indices], kind="stable")
    groups = indices[starts]
    labels, lo, size = np.unique(h[groups], return_index=True, return_counts=True)
    assert int(demand[labels].sum()) == int(demand.sum())
    for label, i, s in zip(labels, lo, size):
        q, r = divmod(int(demand[label]), int(s))
        block = groups[i:i+s]
        if reflected:
            block = len(h)-1-block
        weights[block] += q
        weights[block[:r]] += 1


def test(n, D, data, ordinary=False, direct=False, bounded=False):
    assert D*D >= n and D < n//2
    a, sp, lp = data
    m = a[2:n-1]
    p = sp[2:n-1]
    b = lp[2:n-1]
    prime = p == m
    pp = prime & prime[::-1]
    end = (m <= D) | (m[::-1] <= D)
    h = m.copy()
    big = b > D
    h[big] //= b[big]
    if not ordinary:
        h[prime] = 1
    # In ordinary mode all rows with a small endpoint are frozen.
    allowed = ~end if ordinary else np.ones_like(end)
    one = h == 1
    pool = np.flatnonzero(allowed & (h > 1) & (h <= n//D) & one[::-1])
    has = np.zeros(n//D+1, dtype=bool)
    has[h[pool]] = True
    free = (h > 1) & (h <= n//D)
    ff = np.flatnonzero(allowed & free & free[::-1] &
                        (p.astype(np.int64)*p[::-1] > D))
    good = ff[has[h[ff]] & has[h[::-1][ff]]]
    target = np.flatnonzero(allowed & pp)
    if bounded:
        left = 2*np.bincount(h[pool], minlength=len(has))
        right = left.copy()
        used = []
        for i in good:
            x, y = h[i], h[-1-i]
            if left[x] and right[y]:
                used.append(i)
                left[x] -= 1
                right[y] -= 1
        selection = np.array(used, dtype=np.intp)
    else:
        selection = good
    size = min(len(target), len(selection))
    donor = selection[:size]
    w = np.ones(len(h), dtype=np.int32)
    w[target[:size]] -= 1
    w[donor] -= 1
    for reverse, labels in ((False, h), (True, h[::-1])):
        demand = np.bincount(labels[donor], minlength=len(has))
        distribute(h, pool, demand, w, reverse)
    assert w.min() >= 0 and w.sum() == n-3
    if bounded:
        assert w.max() <= 3
    assert np.all(w[~allowed] == 1)
    # Exhaustive algebraic check: zero marginal change at every exact label.
    # No changed row has two visible nontrivial divisors with lp(d)lp(e)<=D.
    idx = np.flatnonzero(w != 1)
    for labels in (h, h[::-1]):
        diff = np.zeros(int(labels[idx].max(initial=0))+1, dtype=np.int64)
        np.add.at(diff, labels[idx], w[idx]-1)
        assert not diff.any()
    mixed = idx[(h[idx] > 1) & (h[::-1][idx] > 1)]
    assert np.all(sp[h[mixed]].astype(np.int64)*sp[h[::-1][mixed]] > D)
    rem = int(w[pp].sum())
    assert rem == int(pp.sum())-size
    checked = all_moments(n, D, sp, lp, w, ordinary) if direct else "-"
    return (n, D, "ordinary+frozen" if ordinary else "prime-excluded",
            int(pp.sum()), int((end & pp).sum()), len(ff), len(good), len(selection),
            rem, int(w.max()), checked)


def threshold_certificate(n, D, data):
    """The two neighbors certify the exact transition, independently of how D was found."""
    low = test(n, D, data)
    high = test(n, D+1, data)
    assert low[3] == high[3] and low[8] == 0 and low[6] >= low[3] > high[5]
    print("A uncapped, N D_last Fgood(D) G F(D+1):", n, D, low[6], low[3], high[5])


def composite_energy(n, D, data):
    """The s=0 shadow. Use only rows with both large prime factors > D."""
    a, sp, lp = data
    m = a[2:n-1]
    p, b = sp[2:n-1], lp[2:n-1]
    eligible = (b > D) & (b != m)
    ix = np.flatnonzero(eligible & eligible[::-1] &
                        (p.astype(np.int64)*p[::-1] > D))
    left = m[ix]//b[ix]
    right = m[::-1][ix]//b[::-1][ix]
    key = left.astype(np.int64)*n + right
    order = np.argsort(key)
    _, begins, counts = np.unique(key[order], return_index=True, return_counts=True)
    z = np.zeros(len(m), dtype=np.int32)
    pairs = 0
    for start, size in zip(begins[counts >= 2], counts[counts >= 2]):
        block = order[start:start+2*(size//2)]
        assert np.all(key[block] == key[block[0]])
        z[ix[block[::2]]] = 1
        z[ix[block[1::2]]] = -1
        pairs += size//2
    assert not z[~eligible | ~eligible[::-1]].any()
    assert z.sum() == 0 and np.sum((1+z)**2-1) == 2*pairs
    print("CC only, N D rows energy_increase:", n, D, len(ix), 2*pairs)


if __name__ == "__main__":
    print("N D mode G E F Fgood usable remaining max_weight nonzero_moments_direct")
    thresholds = {100000: 372, 1000000: 1372, 4000000: 3036}
    for n in (10000, 100000, 1000000, 4000000):
        data = tables(n)
        for d in sorted({isqrt(n)+1, exact_exponent(n, 51, 100),
                         exact_exponent(n, 52, 100), exact_exponent(n, 56856, 100000)}):
            for ordinary in (False, True):
                for bounded in (False, True):
                    direct = n == 10000 or (n == 100000 and d in (317, 354) and bounded)
                    print(*test(n, d, data, ordinary, direct, bounded),
                          "cap=3" if bounded else "uncapped")
        if n in thresholds:
            threshold_certificate(n, thresholds[n], data)
            composite_energy(n, thresholds[n], data)
        del data
