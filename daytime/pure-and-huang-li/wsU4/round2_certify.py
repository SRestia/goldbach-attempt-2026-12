"""Single-thread integer bounds for the second-round estimates.

python -B round2_certify.py 10 22 round2_cert.jsonl
The output file must be new. The benchmark mode writes only to stdout.
Each line records the results for all even centers in one dyadic interval.
Counters and decisions use integer arithmetic. No FFT or floating-point
logarithm enters these bounds. See round2_proof_zh.md for error analysis.
"""
import os
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[name] = "1"
os.environ["TEMP"] = os.environ["TMP"] = os.getcwd()
import math
import sys
import time
import hashlib
import json
import numpy as np
from numba import njit


Q = 1 << 14
S = 8
F = 1 << 30
C = 49


@njit(cache=False)
def log_part(num, den):
    q = num*F//den
    t = q
    val = 0
    for j in range(15):
        val += t//(2*j+1)
        t = ((t*q)//F*q)//F
    return 2*val


@njit(cache=False)
def make_logs(n):
    arr = np.zeros(n+1, dtype=np.int32)
    l2 = log_part(1, 3)
    b = 1
    k = 0
    for t in range(1, n+1):
        if t == 2*b:
            b += b
            k += 1
        arr[t] = (k*l2 + log_part(t-b, t+b) + (1 << 15)) >> 16
    return arr


def arith(x):
    l = make_logs(x)
    sp = np.ones(x+1, dtype=np.bool_)
    sp[:2] = False
    for i in range(2, math.isqrt(x)+1):
        if sp[i]:
            sp[i*i::i] = False
    primes = np.flatnonzero(sp).astype(np.int32)
    mu = np.ones(x+1, dtype=np.int8)
    mu[0] = 0
    for p0 in primes:
        p = int(p0)
        mu[p::p] *= -1
        if p*p <= x:
            mu[p*p::p*p] = 0
    sp[2] = False
    pi = np.cumsum(sp, dtype=np.int32)
    op = primes[1:]
    return mu, l, pi, op//2, l[op]


@njit(cache=False)
def one_block(lo, hi, mu, l, pi, po, pl):
    # The centers are n=2i, lo<=i<=hi.  po=(p-1)//2, pl~Q*log(p).
    # Descending m enumerates every possible tail, in order.
    size = hi-lo+1
    main2 = np.zeros(size, dtype=np.int64)
    vlo = np.zeros(size, dtype=np.int64)
    vhi = np.zeros(size, dtype=np.int64)
    wlo = np.zeros(size, dtype=np.int64)
    whi = np.zeros(size, dtype=np.int64)
    d = 1
    while d*(d+2) <= 2*hi-3:
        a = np.zeros(size, dtype=np.int64)
        best = np.zeros(size, dtype=np.int64)
        weight = np.zeros(size, dtype=np.int64)
        mmax = (2*hi-3)//d
        if not mmax % 2:
            mmax -= 1
        mud = int(mu[d])
        for m in range(mmax, d, -2):
            mum = int(mu[m])
            if mum == 0 and mud == 0:
                continue
            dm = d*m
            i0 = pi[max(0, 2*lo-dm-1)]
            i1 = pi[2*hi-dm]
            off = (dm+1)//2-lo
            lm = int(l[m])-int(l[d])
            for i in range(i0, i1):
                idx = off + po[i]
                lp = np.int64(pl[i])
                w = lp*lm
                main2[idx] += mud*w
                s = a[idx] + mum*lp
                a[idx] = s
                best[idx] = max(best[idx], abs(s))
                weight[idx] += mum*w
        for i in range(size):
            cnt = (lo+i)//d
            ve0 = max(0, S*(best[i]-cnt)//Q)
            ve1 = (S*(best[i]+cnt)+Q-1)//Q
            we0 = max(0, S*(abs(weight[i])-C*Q*cnt)//(Q*Q))
            we1 = (S*(abs(weight[i])+C*Q*cnt)+Q*Q-1)//(Q*Q)
            if d*max(ve1, we1) > 4500000000 or max(ve1, we1) > 1000000000:
                raise ArithmeticError("large product")
            vlo[i] += d*ve0*ve0
            vhi[i] += d*ve1*ve1
            wlo[i] += d*we0*we0
            whi[i] += d*we1*we1
            if max(vhi[i], whi[i]) > (1 << 62):
                raise ArithmeticError("large sum")
        d += 2
    return main2, vlo, vhi, wlo, whi


def block(k, inputs, chunk=16384):
    x = 2**k
    mu, l, pi, po, pl = inputs
    # Prefix upper bound for powers of odd primes. N-p is never tested.
    pp = 0
    for prime0 in po:
        p = 2*int(prime0)+1
        if p*p > x:
            break
        w = p*p
        while w <= x:
            pp += int(l[p])+1
            w *= p
    digest = hashlib.sha256()
    z = dict(k=k, count=x//4, V_fail=0, V_unknown=0, W_fail=0,
             W_unknown=0, V_low=0, V_high=0, W_low=0, W_high=0,
             lower_min=10**10, lower_fail=0)
    for lo in range(x//4+1, x//2+1, chunk):
        hi = min(x//2, lo+chunk-1)
        data = one_block(lo, hi, mu, l, pi, po, pl)
        digest.update(np.array(data, dtype="<i8").T.tobytes())
        for i, vals in enumerate(zip(*data)):
            n = 2*(lo+i)
            l0 = int(l[n])-1
            l1 = l0+2
            m2, v0, v1, w0, w1 = map(int, vals)
            for name, a0, a1, exp, threshold in (
                ("V", v0, v1, 3, 48), ("W", w0, w1, 1, 16)):
                den = (S*n)**2 * Q**exp
                num0 = a0*l0**exp
                num1 = a1*l1**exp
                if num0 > threshold*den:
                    z[name+"_fail"] += 1
                    z[name+"_last_failure"] = n
                elif num1 > threshold*den:
                    z[name+"_unknown"] += 1
                low = num0*1000//den
                high = (num1*1000+den-1)//den
                if low > z[name+"_low"]:
                    z[name+"_low"] = low
                    z[name+"_low_n"] = n
                if high > z[name+"_high"]:
                    z[name+"_high"] = high
                    z[name+"_high_n"] = n
            # 2 M >= (m2 - C Q * (N/2) * 5) / Q^2.
            # sum_{odd d<=sqrt N} 1/d <= 1 + log(N)/4 <= 5.
            # prime power loss <= 16 pp/Q, log(n)<16 for n<=2^22.
            bup = math.isqrt(5*w1)+1
            lower_scaled = m2 - C*Q*(n//2)*5 - bup*(Q*Q//S) - 32*pp*Q
            lower = lower_scaled*1000000//(2*n*Q*Q)
            if lower <= 0:
                z["lower_fail"] += 1
                z["lower_last_failure"] = n
            if lower < z["lower_min"]:
                z["lower_min"] = lower
                z["lower_n"] = n
    z["digest"] = digest.hexdigest()
    return z


def self_test(inputs):
    mu, l, pi, po, pl = inputs
    # Independent exact checks of the index mapping, arithmetic and rounding.
    from decimal import Decimal, localcontext
    with localcontext() as c:
        c.prec = 55
        for n in range(1, min(len(l), 4097)):
            assert abs(Decimal(n).ln()*Q - int(l[n])) < 1
    for n in range(1, min(len(l), 4097)):
        if n > 1:
            assert sum(int(mu[d]) for d in range(1, n+1) if n%d == 0) == 0
    for low, high in [(4, 175), (187, 510)]:
        aa = one_block(low, high, mu, l, pi, po, pl)
        for y in range(low, high+1):
            n = 2*y
            table = [0]*5
            for d in range(1, math.isqrt(n)+1, 2):
                s = 0
                w = 0
                best = 0
                for m in range(n//d, d, -1):
                    p = n-d*m
                    if p < 3 or any(p%r == 0 for r in range(2, math.isqrt(p)+1)):
                        continue
                    x = int(l[p])
                    delta = x*(int(l[m])-int(l[d]))
                    table[0] += int(mu[d])*delta
                    s += x*int(mu[m])
                    best = max(best, abs(s))
                    w += int(mu[m])*delta
                if d*(d+2) <= 2*high-3:
                    cnt = y//d
                    table[1] += d*max(0, S*(best-cnt)//Q)**2
                    table[2] += d*((S*(best+cnt)+Q-1)//Q)**2
                    table[3] += d*max(0, S*(abs(w)-C*Q*cnt)//(Q*Q))**2
                    table[4] += d*((S*(abs(w)+C*Q*cnt)+Q*Q-1)//(Q*Q))**2
            # one_block includes harmless rounding cushions beyond sqrt(n).
            assert table[0] == aa[0][y-low]
            assert table[1] == aa[1][y-low] and table[3] == aa[3][y-low]
            assert table[2] <= aa[2][y-low] and table[4] <= aa[4][y-low]


if __name__ == "__main__":
    start_k, stop_k = map(int, sys.argv[1:3])
    assert 10 <= start_k <= stop_k <= 22
    arrays = arith(1 << stop_k)
    self_test(arrays)
    dest = open(sys.argv[3], "x", encoding="ascii") if len(sys.argv)>3 else None
    start = time.perf_counter()
    for k in range(start_k, stop_k+1):
        t = time.perf_counter()
        z = block(k, arrays)
        z["seconds"] = round(time.perf_counter()-t, 3)
        z["cumulative"] = round(time.perf_counter()-start, 3)
        row = json.dumps(z, ensure_ascii=True)
        if dest is not None:
            print(row, file=dest, flush=True)
        print(row, flush=True)
    if dest is not None:
        dest.close()
