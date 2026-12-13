"""Finite certificate for the exact test space in 结果.md. No file I/O."""
import os

for env_name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[env_name] = "1"

from math import gcd
import numpy as np


N, Q = 1 << 20, 2
MOD = 16  # checks q=1,2,4,8,16 with base-prime cutoff 2
S, U = 1 << 96, 1 << 50
NB = 5
assert __debug__ and 100_000 <= N < (1 << 22) and N % 2 == 0
assert MOD == 16 and Q == 2


def scaled_step(n):
    """Lower approximation to S log(n/(n-1)), with error < 34."""
    r = 2 * n - 1
    power = r
    out = 0
    for j in range(1, 64, 2):
        term = (2 * S) // (j * power)
        if term == 0:
            return out
        out += term
        power *= r * r
    raise AssertionError("series did not terminate")


def scaled_logs():
    table = [0] * (N + 1)
    step = scaled_step(2)
    for n in range(2, N + 1):
        table[n] = (table[n - 1] + scaled_step(n) if n % 2
                    else table[n // 2] + step)
    return table


def arithmetic():
    prime = np.ones(N, dtype=bool)
    prime[:2] = False
    for p in range(2, int(N**0.5) + 1):
        if prime[p]:
            prime[p*p::p] = False
    base = np.zeros(N, dtype=np.int32)
    sign = np.ones(N, dtype=np.int8)
    hits = np.zeros((2, N), dtype=np.int8)
    dyad = np.zeros_like(hits)
    for p in np.flatnonzero(prime).tolist():
        pk = p
        while pk < N:
            sign[pk::pk] *= -1
            base[pk] = p
            pk *= p
        for j, (lo, hi) in enumerate(((5, 29), (29, 839))):
            if lo <= p < hi:
                hits[j, p::p] = 1
                if p < 2 * lo:
                    dyad[j, p::p] += 1
    f4 = sign * (2 - 3 * hits[0]) * (2 - 3 * hits[1])
    f4[base > 0] = -4
    return base.tolist(), sign.tolist(), f4.tolist(), (dyad[0]*dyad[1]).tolist()


def make_groups():
    # (0, residue, signs) for the four Liouville cells. For side 1 or 2
    # take a prime or power with base > Q and the opposite sign.
    keys = [(0, r, a, b) for r in range(MOD) for a in (-1, 1)
            for b in (-1, 1)]
    keys += [(s, r, t) for s in (1, 2) for r in range(MOD)
             if gcd(r, MOD) == 1 for t in (-1, 1)]
    return {key: i for i, key in enumerate(keys)}


def build():
    groups = make_groups()
    rows, cols = 4 * len(groups), NB * len(groups)
    columns = [[0] * rows for _ in range(cols + 1)]
    detector = [0] * (cols + 1)
    logs = scaled_logs()
    base, sign, f, mark = arithmetic()
    count = prime_pairs = power_pairs = 0
    closed = [0] * cols
    bound = [0] * cols
    for m in range(1, N):
        n = N - m
        p, q = base[m], base[n]
        pm, pn = p == m, q == n
        prime_pairs += int(pm and pn)
        power_pairs += int(p > 0 and q > 0)
        v = -f[m] * f[n]  # 16 times w0 - 16
        a = groups[0, m % MOD, sign[m], sign[n]]
        b = groups[1, m % MOD, sign[n]] if p > Q else -1
        c = groups[2, n % MOD, sign[m]] if q > Q else -1
        if p and q:
            assert v == -16
        ix = -1
        if abs(v) <= 8:
            if p == q == 0:
                ix = a
            elif pm and b >= 0 and q == 0:
                ix = b
            elif pn and c >= 0 and p == 0:
                ix = c
        k = -1
        if ix >= 0:
            t = 20 * m
            part = int(t >= N) + int(t >= 5*N) + int(t >= 15*N) + int(t >= 19*N)
            k = ix * NB + part
            closed[k] += 1
            bound[k] = max(bound[k], abs(v))
        x, y = logs[m] - logs[N], logs[n] - logs[N]
        # The last column stores -16 times the residual. A correction
        # coefficient applies uniformly on its entire support.
        rr = 4 * a
        for j, mult in ((cols, -v), (k, 1)):
            if j < 0:
                continue
            col = columns[j]
            col[rr] += mult * S * S
            col[rr+1] += mult * x * S
            col[rr+2] += mult * y * S
            col[rr+3] += mult * x * y
            for idx, pp, isp, other in ((b, p, pm, y), (c, q, pn, x)):
                if idx < 0:
                    continue
                z = logs[pp] - int(isp) * logs[N]
                u = 4 * idx
                if isp:
                    col[u] += mult * S * S
                    col[u+2] += mult * other * S
                col[u+1] += mult * z * S
                col[u+3] += mult * z * other
        # Detector is twice the value after reflection symmetrization.
        if N <= 3 * m <= 2 * N:
            for isp, opp in ((pm, n), (pn, m)):
                if isp and mark[opp]:
                    assert base[opp] == 0
                    count += mark[opp]
                    coeff = sign[opp] * mark[opp]
                    detector[cols] += coeff * v
                    if k >= 0:
                        detector[k] += coeff
    print("N Q modulus rows cols min_bin", N, Q, MOD, rows, cols, min(closed))
    print("ordered prime pairs and prime-power pairs", prime_pairs, power_pairs)
    assert (prime_pairs, power_pairs, count, min(closed)) == (8478, 8487, 4152, 142)
    return columns, detector, count, bound


def certify(columns, detector, count, bound):
    # M, r approximations with denominator S^2. All rounding and summation
    # errors in the actual log moments are bounded with integers below.
    raw = list(zip(*columns))
    matrix = np.array(raw, dtype=np.float64) / float(S*S)
    M = matrix[:, :-1]
    r = matrix[:, -1] / 16
    C = np.linalg.pinv(M)
    x = C @ r
    print("candidate max correction, max residual", float(np.max(np.abs(x))),
          float(np.max(np.abs(M @ x - r))))
    # After this point floating-point values are only used for display.
    xx = [round(t * U) for t in x.tolist()]
    cc = [[round(t * U) for t in row] for row in C.tolist()]
    cnorm = max(sum(map(abs, row)) for row in cc)  # scaled by U
    # |log n - approx| <= 44*34/S. Every log in the features has
    # magnitude <= 16, so 120000/S bounds the error per feature.
    err = 120_000 * N * S
    defect = residual = 0
    sparsec = [[(i, v) for i, v in enumerate(row) if v] for row in cc]
    for i, row in enumerate(raw):
        v = [0] * len(raw)
        v[i] = U * S * S
        acc = 0
        for j, z in enumerate(row[:-1]):
            if z:
                acc += z * xx[j]
                for h, w in sparsec[j]:
                    v[h] -= z * w
        defect = max(defect, sum(map(abs, v)))
        residual = max(residual, abs(U * row[-1] - 16 * acc))
    defect += len(cc) * err * cnorm
    residual += 16 * err * (U + sum(map(abs, xx)))
    den = U * S * S
    print("upper bounds ||I-MC||inf, ||r-Mx||inf, ||dx||inf",
          defect / den, residual / (16 * den), 2 * cnorm * residual / (16 * U * den))
    assert 10**12 * defect < 35 * den
    assert 10**11 * residual < 2 * 16 * den
    assert 10**13 * 2 * cnorm * residual < 22 * 16 * U * den
    max_scaled = max(16 * abs(w) + v * U for w, v in zip(xx, bound))
    print("max |W-1| on changed bins before error allowance", max_scaled / (16 * U))
    assert 10**8 * max_scaled + 16 * U < 90_500_000 * 16 * U
    d = detector[-1] * U + 16 * sum(v * w for v, w in zip(detector[:-1], xx))
    print("detector multiplicity, change, change per hit", count // 2,
          d / (32 * U), d / (16 * U * count))
    # The error in the average is < 2.2e-12, using a looser 1e-10 here.
    assert 2_377_732_301 * 16 * U * count < 10**10 * d
    assert 10**10 * d < 2_377_732_399 * 16 * U * count
    print("CERTIFIED")


if __name__ == "__main__":
    certify(*build())
