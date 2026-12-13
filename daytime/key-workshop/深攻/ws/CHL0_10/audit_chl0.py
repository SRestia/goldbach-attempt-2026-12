"""CHL0_10. Python 3.10+, standard library only. Run without -O."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import csv
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import fsum, gcd, isqrt, lcm, log, prod
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


@lru_cache(None)
def factor(x):
    assert x >= 1
    result = {}
    p = 2
    while p*p <= x:
        while x % p == 0:
            result[p] = result.get(p, 0) + 1
            x //= p
        p += 1
    if x > 1:
        result[x] = 1
    return result


def mu(x):
    f = factor(x)
    return 0 if any(v > 1 for v in f.values()) else (-1)**len(f)


def base(x):
    f = factor(x)
    return next(iter(f)) if len(f) == 1 else 0


def phi(x):
    return prod((p-1)*p**(e-1) for p, e in factor(x).items())


# A Counter represents a signed polynomial in log(prime). Never use Counter
# addition/subtraction operators, since those discard negative coefficients.
def add(poly, p, x, coeff):
    if p and coeff:
        for r, v in factor(x).items():
            poly[min(p, r), max(p, r)] += coeff*v


def total(*parts):
    out = Counter()
    for part in parts:
        out.update(part)
    return out


def value(poly):
    return fsum(v*log(p)*log(r) for (p, r), v in poly.items())


def counts(N):
    G, W, Pm, Pn = (Counter() for _ in range(4))
    R = 0
    for n in range(2, N):
        m = N-n
        p, r = base(n), base(m)
        if p and r:
            add(G, p, r, 1)
            if m != r:
                add(Pm, p, r, 1)
            elif n != p:
                add(Pn, p, r, 1)
            else:
                add(W, p, r, 1)
                R += 1
    assert G == total(W, Pn, Pm)
    return G, W, Pm, Pn, R


def endpoint(N, q):
    # B_q is log(num/den). Its sign, including ties, is exact.
    B = Counter()
    for n in range(N-q, 0, -q):
        p = base(n)
        if p:
            B[p] += mu(N-n)
    if not mu(q):
        assert not any(B.values())
    num = prod(p**v for p, v in B.items() if v > 0)
    den = prod(p**(-v) for p, v in B.items() if v < 0)
    sign = (num > den) - (num < den)
    Yq, Tq = Counter(), Counter()
    for p, v in B.items():
        add(Yq, p, q, v*mu(q))
        add(Tq, p, q, v*sign)
    if q == 1:
        assert not any(Yq.values()) and not any(Tq.values())
    return Yq, Tq


def grid(N):
    # Independent d-first enumeration of all complementary k, then remove
    # the slice k=K precisely when K reaches that integer.
    bins = [Counter() for _ in range(N)]
    for d in range(1, N):
        for m in range(d, N, d):
            add(bins[m//d], base(N-m), m//d, mu(d)*mu(m)**2)
    G, W, Pm, Pn, _ = counts(N)
    V, Y, C = total(*bins), Counter(), Counter()
    assert G == total(V, Pm)
    cases = 0
    for twice in range(2, 2*N):
        if twice % 2 == 0:
            q = twice//2
            part, _ = endpoint(N, q)
            assert part == bins[q], (N, q)
            (Y if gcd(q, N) == 1 else C).update(part)
            V.subtract(bins[q])
        if twice >= 3:
            assert total(Y, C, V) == total(W, Pn), (N, twice)
            cases += 1
    return cases


def old_and_new_boundary():
    N, alpha = 10, 2
    direct, cut, uncut, extra = Counter(), Counter(), Counter(), []
    for n in range(1, N):
        m = N-n
        for d in range(alpha+1, m+1):
            if m % d == 0:
                add(direct, base(n), d, -mu(m)**2*mu(d))
    for k in range(1, (N-2)//alpha+1):
        for n in range(N-k, 0, -k):
            term = Counter()
            add(term, base(n), (N-n)//k, -mu(k)*mu(N-n))
            uncut.update(term)
            if n < N-alpha*k:
                cut.update(term)
            elif any(term.values()):
                extra.append((k, n))
    assert cut == direct
    uncut.subtract(direct)
    assert uncut == Counter({(2, 2): 2}) and extra == [(1, 8), (3, 4)]
    # Wrongly allowing m=Kd in V at K=3 duplicates this small-k slice.
    repeated = Counter()
    for d in range(1, 4):
        add(repeated, base(N-3*d), 3, mu(d)*mu(3*d)**2)
    assert repeated == Counter({(3, 7): 1, (2, 3): -1})
    assert endpoint(10, 3)[0] == repeated
    print("Old uncut excess = 2 log(2)^2 at", extra)
    print("New V with weak inequality excess at N=10,K=3 = log(3) log(7/2)")


def sample(N, H=5):
    # beta=2/3. Test both inequalities by cubing, including perfect cubes.
    lo, hi = 1, N
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**3 <= N*N:
            lo = mid
        else:
            hi = mid
    Q = lo
    D = 0
    while (D+1)**3 < N:
        D += 1
    G, W, Pm, Pn, R = counts(N)
    Y, C, T = Counter(), Counter(), Counter()
    # Cross-check the endpoint magnitude numerically from n-first sums,
    # with no mu(q) factor, including all non-squarefree q.
    sums = [0.0]*(Q+1)
    for n in range(2, N):
        p, m = base(n), N-n
        if not p or not mu(m):
            continue
        w = mu(m)*log(p)
        for h in range(1, isqrt(m)+1):
            if m % h == 0:
                if h <= Q:
                    sums[h] += w
                if h*h != m and m//h <= Q:
                    sums[m//h] += w
    numeric_T = fsum(log(q)*abs(sums[q]) for q in range(2, Q+1) if gcd(q, N) == 1)
    for q in range(1, Q+1):
        part, absolute = endpoint(N, q)
        if gcd(q, N) == 1:
            Y.update(part)
            if q >= 2:
                T.update(absolute)
        else:
            C.update(part)
    V, good, bad, tail = (Counter() for _ in range(4))
    by_d, by_te = Counter(), Counter()
    for d in range(1, D+1):
        for n in range(N-d, 0, -d):
            m = N-n
            if m**3 > N*N*d**3:
                add(V, base(n), m//d, mu(d)*mu(m)**2)
        if not mu(d):
            continue
        for b in range(1, max(H, isqrt(N-1))+1):
            if not mu(b):
                continue
            z = lcm(b*b, d)
            group = tail if b > H else bad if gcd(z, N) != 1 else good
            if group is good:
                by_d[d] += Fraction(mu(b)*mu(d), phi(z))
            for m in range(z, N, z):
                if m//d > Q:
                    add(group, base(N-m), m//d, mu(b)*mu(d))
    # Compare coefficients of each integral I_d before numerical evaluation.
    for b in range(1, H+1):
        if not mu(b) or gcd(b, N) != 1:
            continue
        for t in range(1, b+1):
            if b % t:
                continue
            for e in range(1, D//t+1):
                if gcd(e, b*N) == 1:
                    by_te[t*e] += Fraction(mu(b)*mu(t)*mu(e), phi(b*b)*phi(e))
    assert by_d == by_te
    assert V == total(good, bad, tail)
    assert G == total(Y, C, V, Pm) and total(W, Pn) == total(Y, C, V)
    assert abs(numeric_T-value(T)) <= 1.e-10*max(1, abs(numeric_T))
    assert abs(value(Y)) <= value(T) + 1.e-10
    K = N**(2/3)
    M = fsum(float(c)*(N*(log(N/d)-1)-K*d*(log(K)-1)) for d,c in by_d.items())
    return dict(N=N, Q=Q, D=D, target=value(T), Y=value(Y), C=value(C), V=value(V),
                Pm=value(Pm), G=value(G), Pn=value(Pn), W=value(W), R=R, H=H,
                good=value(good), bad=value(bad), tail=value(tail), M=M,
                good_minus_M=value(good)-M)


if __name__ == "__main__":
    print("OMP_NUM_THREADS =", os.environ["OMP_NUM_THREADS"])
    old_and_new_boundary()
    cases = sum(grid(N) for N in range(4, 201, 2))
    assert cases == 19899
    print("Grid passed:", cases)
    rows = [sample(N) for N in (4, 10, 30, 64, 100, 128, 216, 512, 1000,
                                1024, 4096, 10000, 32768, 100000)]
    print("Samples passed:", len(rows))
    with Path(__file__).with_name("checks.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        for row in rows:
            writer.writerow({k: (f"{v:.9f}" if isinstance(v, float) else v) for k,v in row.items()})
