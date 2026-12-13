"""Finite, rescaled checks for WB7_06. No files are read or written."""
import os

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import math
import json
import numpy as np


def sieve(n):
    prime = np.ones(n + 1, dtype=bool)
    prime[:2] = False
    for p in range(2, math.isqrt(n) + 1):
        if prime[p]:
            prime[p*p::p] = False
    primes = np.flatnonzero(prime).tolist()
    lam = np.ones(n + 1, dtype=np.int8)
    sf = np.ones(n + 1, dtype=bool)
    power = prime.copy()
    theta = np.zeros(n + 1)
    theta[prime] = np.log(primes)
    for p in primes:
        lam[p::p] *= -1
        if p*p <= n:
            sf[p*p::p*p] = False
            t = p*p
            while t <= n:
                power[t] = True
                lam[t::t] *= -1
                t *= p
    mu = lam * sf
    # P, B, and three other states determined by (Liouville, Moebius).
    state = np.select([prime, mu == -1, mu == 1, lam == -1],
                      [0, 1, 2, 3], default=4).astype(np.int8)
    assert lam[1] == 1 and mu[1] == 1 and lam[12] == -1 and mu[12] == 0
    assert power[49] and not power[12] and mu[105] == -1 and mu[6] == 1
    return prime, primes, power, theta, lam, mu, state


def mask(n, z, prime, primes):
    # Small finite analog. The asymptotic H <= X^beta budget is NOT imposed.
    k = 1
    while z**k < n:
        k += 1
    degree = math.ceil(1.5 * math.sqrt(k))
    x = (k + 1 - 2*np.arange(k+1)) / (k-1)
    values = np.polynomial.chebyshev.chebval(x, [0]*degree + [1])
    values /= values[0]
    elementary = np.zeros(degree + 1)
    elementary[0] = 1.0
    counts = np.zeros(n+1, dtype=np.int8)
    for p in primes:
        if p > z**3:
            break
        if p > z:
            counts[p::p] += 1
            elementary[1:] += elementary[:-1] / p
    c = sum(elementary[j]*np.diff(values, n=j)[0] for j in range(degree+1))
    a = (values[counts] - c)/(1.0-c)
    a[prime] = 1.0
    assert np.max(np.abs(a)) <= 1 and (a[counts.astype(bool) & ~prime] < 0).all()
    return a, dict(z=z, K=k, degree=degree, c=float(c), min_A=float(a.min()))


def interval_max(arr):
    if not arr.size:
        return 0.0
    sums = np.cumsum(arr)
    return float(sums.max(initial=0) - sums.min(initial=0))


def limiting_center(h):
    # For fixed h the elementary symmetric functions of 1/p tend to
    # log(3)^j/j!. Use rational arithmetic for all polynomial coefficients.
    from fractions import Fraction
    k, degree = h*h, 3*h//2
    def T(i):
        x = Fraction(k+1-2*i, k-1)
        a, b = Fraction(1), x
        for _ in range(1, degree):
            a, b = b, 2*x*b-a
        return b
    vals = [T(i)/T(0) for i in range(degree+1)]
    terms = []
    for j in range(degree+1):
        terms.append(float(vals[0]/math.factorial(j))*math.log(3)**j)
        vals = [b-a for a,b in zip(vals,vals[1:])]
    return math.fsum(terms)


def unsigned(n, delta, level):
    # Aggregate all d*e <= level, including the maximum over intervals.
    total = 0
    for d in range(1, level+1):
        for e in range(1, level//d+1):
            g = math.gcd(d,e)
            if n % g:
                continue
            v = e//g
            step = d*v
            first = d*((n//g)*pow(d//g, -1, v) % v) or step
            total += interval_max(delta[first-1::step])
    return total/n


def run(n, bins=4, q=4, lo=11, hi=29):
    assert n % 4 == 0
    prime, primes, power, theta, lam, mu, state = sieve(n)
    half = n//2
    m = np.arange(1, half, dtype=np.int32)
    r = n-m
    cell = ((m-1)*bins//(half-1))*q + m % q
    key = (cell*25 + 5*state[m] + state[r]).astype(np.int32)
    size = bins*q*25
    counts = np.bincount(key, minlength=size).reshape(-1, 5, 5)
    targets = counts.copy()
    for (i, j), sign in [((0,0),-1),((0,1),1),((1,0),1),((1,1),-1)]:
        targets[:, i, j] += sign*counts[:, 0, 0]
    assert (targets >= 0).all() and (targets <= 2*counts).all()
    pp = prime[m] & prime[r]
    frozen = (power[m] & power[r] & ~pp) | (m == 1)
    assert not prime[half]
    order = np.argsort(key, kind="stable")
    ends = np.cumsum(counts.ravel())
    rng = np.random.default_rng(706 + n)
    report = dict(N=n, ordered_PP=int(2*pp.sum()), level=int(n**0.6))
    masks = []
    for z in (lo, hi):
        a, info = mask(n,z,prime,primes)
        raw = 1 - lam[m]*lam[r]*a[m]*a[r]
        assert (raw[pp] == 0).all() and raw.min() >= 0 and raw.max() <= 2
        raw[frozen] = 1
        info["raw_LL_error"] = float(2*np.sum((raw-1)*lam[m]*lam[r])/n)
        w = (2*(rng.random(m.size) < raw/2)).astype(np.int8)
        w[frozen] = 1
        adjusted = 0
        start = 0
        for end, want in zip(ends, targets.ravel()):
            group = order[start:end]
            start = end
            diff = int(want - w[group].sum())
            if diff:
                pool = group[(~frozen[group]) & (w[group] == (0 if diff>0 else 2))]
                use = rng.choice(pool, size=(abs(diff)+1)//2, replace=False)
                w[use] += (2 if diff>0 else -2)
                if diff % 2:
                    w[use[-1]] = 1
                adjusted += abs(diff)
        got = np.bincount(key, weights=w, minlength=size).reshape(-1, 5, 5)
        assert np.array_equal(got, targets)
        assert (w[pp] == 0).all() and (w[frozen] == 1).all()
        assert w.min() >= 0 and w.max() <= 2
        info["max_table_error"] = int(np.max(np.abs(got-targets)))
        info["ordered_L1_repair_over_N"] = 2*adjusted/n
        delta = np.concatenate((w-1, np.zeros(1, dtype=np.int8), w[::-1]-1))
        assert np.array_equal(delta,delta[::-1])
        assert np.dot(delta.astype(np.int64), lam[1:n]*lam[n-1:0:-1]) == 0
        assert np.dot(delta.astype(np.int64), mu[1:n]*mu[n-1:0:-1]) == 0
        info["unsigned_max_sum_over_N"] = unsigned(n,delta,report["level"])
        for label, sign in (("lambda", lam), ("mu",mu)):
            agg = 0.0
            detector = 0.0
            terms = delta*theta[n-1:0:-1]
            for d in range(1,hi+1):
                seq = terms[d-1::d]
                vals = seq*sign[1:1+seq.size]
                if d <= lo:
                    agg += interval_max(vals)
                elif prime[d]:
                    detector += float(vals.sum())
            info[label+"_small_max_sum_over_N"] = agg/n
            info[label+"_detector_over_N"] = detector/n
        report[str(z)] = info
        masks.append(w)
    diff = masks[0]-masks[1]
    assert (diff[power[m] & power[r]] == 0).all() and diff[0] == 0
    # Evaluate directly on 1+(W-V)/2, including both orientations.
    diff_full = np.concatenate((diff,[0],diff[::-1]))*0.5
    delta_theta = diff_full*theta[n-1:0:-1]
    shift = sum(float(np.dot(delta_theta[p-1::p], lam[1:1+(n-1)//p]))
                for p in primes if lo < p <= hi)
    report["T_plus_detector_over_N"] = shift/n
    expect = (report[str(lo)]["lambda_detector_over_N"] -
              report[str(hi)]["lambda_detector_over_N"])/2
    assert abs(shift/n - expect) < 1e-12
    return report


if __name__ == "__main__":
    print("Limiting centers", {h: limiting_center(h) for h in (20,22)})
    for n in (1_000_000, 2_000_000, 4_000_000):
        print(json.dumps(run(n), indent=2), flush=True)
