"""Exact finite checks for jiu1_r2_lift.md.  Run with python -B.

The small exhaustive cases change K,z,w to enforce Y^2/q<z.  Their literal
occupancy threshold ceil(log(X)^3) is vacuous, so b>=2 is reported separately.
The literal-scale cases use the actual parameters but check only lifted classes.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
import json
from math import ceil, comb, gcd, isqrt, log, prod
from pathlib import Path

import numpy as np


@lru_cache(None)
def factors(n):
    ans = []
    m = n
    p = 2
    while p * p <= m:
        if m % p == 0:
            ans.append(p)
            while m % p == 0:
                m //= p
        p += 1
    if m > 1:
        ans.append(m)
    return tuple(ans)


def threshold(b, g):
    return 125 * g < 62 * b


def totient_sum(low, high):
    phi = np.arange(high + 1, dtype=np.int64)
    for p in range(2, high + 1):
        if phi[p] == p:
            phi[p::p] -= phi[p::p] // p
    return int(phi[low:].sum())


def random_tail(edges, checked):
    """Independent symmetric labels of first factors, including repeated labels."""
    graph = defaultdict(list)
    for a, b in edges:
        assert a != b
        graph[a].append(b)
        graph[b].append(a)
    assert max(map(len, graph.values())) <= 2
    seen, components = set(), []
    for root in graph:
        if root in seen:
            continue
        stack, vertices = [root], []
        while stack:
            i = stack.pop()
            if i not in seen:
                vertices.append(i)
                seen.add(i)
                stack.extend(graph[i])
        size = sum(len(graph[i]) for i in vertices) // 2
        cycle = size == len(vertices)
        assert size == len(vertices) - 1 + int(cycle)
        components.append((size, cycle))
    key = tuple(sorted(components))
    if key in checked:
        return checked[key]
    # Paths allow all edge disagreement patterns.  A cycle needs even parity.
    ways = [1]
    for size, cycle in components:
        temp = [0] * (len(ways) + size)
        for g in range(size + 1):
            if cycle and (size - g) % 2:
                continue
            for i, count in enumerate(ways):
                temp[i + g] += count * comb(size, g)
        ways = temp
    b = len(edges)
    prob = Fraction(sum(t for g, t in enumerate(ways) if threshold(b, g)), sum(ways))
    if len(graph) <= 16:
        pos = {v: i for i, v in enumerate(graph)}
        count = 0
        for bits in range(1 << len(pos)):
            g = sum(((bits >> pos[i]) ^ (bits >> pos[j])) & 1 == 0 for i, j in edges)
            count += threshold(b, g)
        assert prob == Fraction(count, 1 << len(pos))
    checked[key] = prob
    return prob


def exhaustive(X, z, w):
    K = 2 * X // z + 1
    lo, hi = 2 * K * X, 8 * K * X
    assert (2 * X) ** 2 < lo * z
    ends = [X * j // 4 for j in range(5, 9)]
    numbers = [n for n in range(w + 1, 2 * X + 1) if z <= factors(n)[0] < n]
    points = [(m, n) for m in numbers for n in numbers if gcd(m, n) == 1]
    same = [(factors(m)[0] >= w) == (factors(n)[0] >= w) for m, n in points]
    maxima = [max(t) for t in points]
    classes = defaultdict(set)
    # Recover every b>=2 class from its pairwise determinants.  No hash sampling.
    ma, na = np.asarray(points, dtype=np.int64).T
    for i, (m, n) in enumerate(points):
        det = np.abs(m * na[i + 1:] - n * ma[i + 1:])
        assert not np.any(det == 0)
        for h in range(1, (2 * X) ** 2 // lo + 1):
            ii = np.flatnonzero((det >= lo * h) & (det <= hi * h) & (det % h == 0))
            for off in ii:
                q = int(det[off]) // h
                j = i + 1 + int(off)
                a, b = points[j]
                if gcd(q, m * n * a * b) != 1:
                    continue
                alpha = n * pow(m, -1, q) % q
                assert gcd(alpha, q) == 1 and (b - alpha * a) % q == 0
                assert gcd(m, a) == gcd(n, b) == 1
                classes[q, alpha].update((i, j))
    classes = dict(classes)
    total_classes = totient_sum(lo, hi)

    @lru_cache(None)
    def valid_q(ps):
        count = 0
        for r in range(len(ps) + 1):
            for group in combinations(ps, r):
                d = prod(group)
                count += (-1)**r * (hi // d - (lo - 1) // d)
        return count

    summaries, checked = [], {}
    B = ceil(log(X)**3)
    for Y in ends:
        # Count all point occurrences by inclusion-exclusion in q, then subtract
        # the b>=2 contributions to recover the singleton classes exactly.
        singles = Counter()
        for i, (m, n) in enumerate(points):
            if maxima[i] <= Y:
                singles[int(same[i])] += valid_q(tuple(sorted(factors(m) + factors(n))))
        hist = Counter()
        tail = Fraction(0)
        parallel = 0
        largest = None
        for (q, alpha), whole in classes.items():
            ids = [i for i in whole if maxima[i] <= Y]
            b = len(ids)
            if b < 2:
                continue
            g = sum(same[i] for i in ids)
            assert (b - 1) * q <= 2 * Y**2
            singles[1] -= g
            singles[0] -= b - g
            hist[b, g] += 1
            edge = [(factors(points[i][0])[0], factors(points[i][1])[0]) for i in ids]
            parallel += len(set(tuple(sorted(e)) for e in edge)) < b
            tail += random_tail(edge, checked)
            if largest is None or b > largest["b"]:
                largest = dict(q=q, alpha=alpha, b=b, g=g, rows=[points[i] for i in sorted(ids)])
        for g in (0, 1):
            assert singles[g] >= 0
            hist[1, g] = singles[g]
        hist[0, 0] = total_classes - sum(hist.values())
        assert hist[0, 0] >= 0
        full = sum(t for (b, g), t in hist.items() if b >= B and threshold(b, g))
        assert (B - 1) * lo > 2 * Y**2 and full == 0
        summaries.append(dict(
            Y=Y, total_classes=total_classes,
            histogram_b_g_count=[[b, g, n] for (b, g), n in sorted(hist.items()) if n],
            max_b_example=largest, cutoff_log_cubed=B, bad_at_log_cubed=full,
            classes_b_at_least_2=sum(n for (b, g), n in hist.items() if b >= 2),
            bad_diagnostic_b_at_least_2=sum(n for (b, g), n in hist.items() if b >= 2 and threshold(b, g)),
            expected_bad_diagnostic_fair_signs=str(tail), parallel_edge_classes=parallel))

    # Check the slope lift in both directions for each nonempty lifted class.
    raw = defaultdict(list)
    for m in numbers:
        for n in numbers:
            if X <= m + n < 2 * X and (m + n) % 2 == 0:
                raw[m + n].append((m, n))
    lift = Counter()
    for N in range(X, 2 * X, 2):
        Y = next(y for y in ends if y >= N)
        for k in range(K, 2 * K + 1):
            q = 2 * k * N
            local = defaultdict(list)
            for m, n in raw[N]:
                lift["row_copies"] += 1
                if gcd(m, n) > 1:
                    lift["nonprimitive"] += 1
                elif gcd(m * n, 2 * k) > 1:
                    lift["nonunit"] += 1
                else:
                    t = pow(m, -1, 2 * k)
                    alpha = (t * N - 1) % q
                    assert gcd(alpha, q) == 1 and (n - alpha * m) % q == 0
                    local[alpha].append((m, n))
                    lift["survivors"] += 1
            for alpha, rows in local.items():
                lift["occupied"] += 1
                if (q, alpha) in classes:
                    ref = sorted(points[i] for i in classes[q, alpha] if maxima[i] <= Y)
                    assert sorted(rows) == ref
                else:
                    assert len(rows) == 1
                if len(rows) >= 2:
                    lift["multi"] += 1
    assert lift["row_copies"] == lift["nonprimitive"] + lift["nonunit"] + lift["survivors"]
    # An independent full row-by-row pass through the smallest parameter box.
    if X == 64:
        brute = {}
        for q in range(lo, hi + 1):
            counts = defaultdict(list)
            for i, (m, n) in enumerate(points):
                if gcd(m * n, q) == 1:
                    counts[n * pow(m, -1, q) % q].append(i)
            for alpha, ids in counts.items():
                if len(ids) >= 2:
                    brute[q, alpha] = set(ids)
        assert brute == classes
    return dict(X=X, z=z, w=w, K=K, q_range=[lo, hi], pair_count=len(points),
                max_possible_det_quotient=(2 * X) ** 2 // lo,
                graph_signatures_checked=len(checked), independent_full_pass=(X == 64),
                by_upper_endpoint=summaries, lifted_all_even_centers=dict(lift))


def literal():
    X = 2**25
    L = log(X)
    K, z, w = int(X / L**6), ceil(X**(1/20)), ceil(X**(1/11))
    assert (K, z, w) == (1, 3, 5)
    centers = [X, X + 4]
    # Odd number 2i+1 has index i.
    prime = np.ones((max(centers) + 1) // 2, dtype=bool)
    prime[0] = False
    for p in range(3, isqrt(max(centers)) + 1, 2):
        if prime[p // 2]:
            prime[p*p//2::p] = False
    result = []
    for N in centers:
        Y = 5 * X // 4
        total = good = prim = prim_good = 0
        count = Counter()
        examples = defaultdict(list)
        for first in range(7, N - 5, 2**20):
            m = np.arange(first, min(first + 2**20, N - 5), 2, dtype=np.int64)
            m = m[~prime[m // 2] & ~prime[(N - m) // 2]]
            same = (m % 3 == 0) == ((N - m) % 3 == 0)
            total += len(m)
            good += int(same.sum())
            keep = np.ones(len(m), dtype=bool)
            for p in factors(N):
                if p > 2:
                    keep &= m % p != 0
            m, same = m[keep], same[keep]
            prim += len(m)
            prim_good += int(same.sum())
            for k in range(K, 2*K+1):
                assert 2*k in (2, 4)
                for t in range(1, 2*k, 2):
                    # t is its own inverse modulo 2 or 4.
                    loc = m % (2*k) == t
                    count[k, t, 0] += int(loc.sum())
                    count[k, t, 1] += int(same[loc].sum())
                    if len(examples[k, t]) < 100:
                        examples[k, t].extend(map(int, m[loc][:100]))
        out = []
        for (k, t), arr in sorted(examples.items()):
            q, alpha = 2*k*N, t*N-1
            b, g = count[k, t, 0], count[k, t, 1]
            assert gcd(alpha, q) == 1
            assert all((N-m-alpha*m) % q == 0 and gcd(m*(N-m), q) == 1 for m in arr)
            pair = next(((m, a) for m, a in combinations(arr, 2) if gcd(m, a) > 1), None)
            assert pair is not None
            m, a = pair
            quotient = abs(m*(N-a)-a*(N-m))//q
            assert quotient >= z and quotient % gcd(m, a) == 0
            out.append(dict(k=k, t=t, q=q, alpha=alpha, b=b, g=g, same_fraction=g/b,
                            bad=(b >= ceil(L**3) and threshold(b, g)),
                            same_side_counterexample=dict(m=m, other_m=a, gcd=gcd(m, a),
                                                          abs_det_over_q=quotient)))
        assert sum(row["b"] for row in out) == (K + 1) * prim
        assert sum(row["g"] for row in out) == (K + 1) * prim_good
        result.append(dict(N=N, Y=Y, raw_b=total, raw_g=good, raw_fraction=good/total,
                           primitive_b=prim, primitive_g=prim_good, primitive_fraction=prim_good/prim,
                           lifted_classes=out))
    return dict(X=X, z=z, w=w, K=K, cutoff_log_cubed=ceil(L**3), centers=result)


def main():
    data = {
        "scope": [
            "Small exhaustive boxes use modified K,z,w satisfying Y^2/q < z.",
            "For the small boxes b>=2 is a separate diagnostic. The log-cubed cutoff is never reached.",
            "Literal boxes enumerate the lifted subfamily only. The determinant restriction fails there.",
            "All counts are integer. Random expectations are rational. No test of an asymptotic limit."
        ],
        "exhaustive": [exhaustive(*row) for row in [(64,3,5), (128,5,7), (256,11,17), (512,19,23)]],
        "literal_lift_only": literal()
    }
    dest = Path(__file__).with_suffix(".json")
    dest.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print("Wrote", dest.name)
    for case in data["exhaustive"]:
        row = case["by_upper_endpoint"][-1]
        print(case["X"], row["classes_b_at_least_2"], row["bad_diagnostic_b_at_least_2"],
              row["expected_bad_diagnostic_fair_signs"], row["max_b_example"])
    for row in data["literal_lift_only"]["centers"]:
        print(row)


if __name__ == "__main__":
    main()
