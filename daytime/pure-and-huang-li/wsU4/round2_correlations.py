"""Numerical checks for the Mobius-prime correlation estimates in round 2.

Python -B round2_correlations.py fft 10 22
Python -B round2_correlations.py tail 10 25 48
Uses a single CPU thread.  Numbers in the FFT tables are floating-point
diagnostics, not rigorous certificates.  No input files are used.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import sys
import math
import time
import gc
import numpy as np
from scipy import fft as ft


def arithmetic(x):
    """Return mu[1..x], and theta at odd arguments 1,3,...,x-1."""
    sieve = np.ones(x+1, dtype=np.bool_)
    sieve[:2] = False
    for p in range(2, math.isqrt(x)+1):
        if sieve[p]:
            sieve[p*p::p] = False
    primes = np.flatnonzero(sieve)
    mu = np.ones(x+1, dtype=np.int8)
    mu[0] = 0
    # Each squarefree number has at most one factor > sqrt(x).
    rem = np.arange(x+1, dtype=np.int32)
    for p0 in primes:
        p = int(p0)
        if p*p > x:
            break
        rem[p::p] //= p
        mu[p::p] *= -1
        mu[p*p::p*p] = 0
    mu[rem > 1] *= -1
    del rem
    theta = np.zeros(x//2, dtype=np.float64)
    theta[primes[1:]//2] = np.log(primes[1:])
    return mu, theta, primes


def odd_pp(x, primes):
    # theta only contains odd primes. N is even, so its complement is odd.
    pp = np.zeros(x//2, dtype=np.float64)
    for p0 in primes[1:]:
        p = int(p0)
        if p*p > x:
            break
        q = p*p
        while q < x:
            pp[q//2] = math.log(p)
            q *= p
    return pp


def summary(y, n):
    a = int(np.argmax(y))
    b = int(np.argmin(y))
    return dict(min=float(y[b]), atmin=int(n[b]), median=float(np.median(y)),
                q99=float(np.quantile(y, .99)), max=float(y[a]), atmax=int(n[a]))


def fft_block(k):
    """One dyadic block, all even centers, zero-padded linear convolution."""
    x = 2**k
    mu, theta, primes = arithmetic(x)
    pp = odd_pp(x, primes)
    g = ft.fft(theta, x, workers=1)
    sl = slice(x//4, x//2)
    t = x//4
    n = np.arange(x//2+2, x+1, 2, dtype=np.int64)
    ln = np.log(n)
    energy = np.zeros(t)
    plain = np.zeros(t)
    abs_sum = np.zeros(t)
    signed = np.zeros(t)
    short = np.zeros(x//2)
    shape = np.zeros(t)
    for d in range(1, math.isqrt(x)+1, 2):
        # Argument dm is odd, at index (dm-1)/2. m must exceed d.
        m0 = d+2
        stop = (x-1)//d
        if m0 > stop:
            continue
        m = np.arange(m0, stop+1, 2, dtype=np.int64)
        v = np.log(m/d)
        loc = slice((d*m0-1)//2, x//2, d)
        if mu[d]:
            short[loc] += int(mu[d])*v
        h = np.zeros(x, dtype=np.complex128)
        h.real[loc] = mu[m]
        h.imag[loc] = mu[m]*v
        del m, v
        h = ft.fft(h, overwrite_x=True, workers=1)
        h *= g
        h = ft.ifft(h, overwrite_x=True, workers=1)
        a, b = h.real[sl], h.imag[sl]
        energy += d*b*b
        plain += d*a*a
        abs_sum += np.abs(b)
        signed += b
        shape += 1.0/d * (n > d*d)
        del h, a, b
    # Two further FFT products: short term M, and the prime power remainder.
    h = np.zeros(x, dtype=np.complex128)
    h.real[:x//2] = short
    h.imag[:x//2] = pp
    del short
    h = ft.fft(h, overwrite_x=True, workers=1)
    h *= g
    h = ft.ifft(h, overwrite_x=True, workers=1)
    main = h.real[sl].copy()/2
    correction = h.imag[sl].copy()
    del h
    # A direct convolution is used only to cross-check the identity.
    g *= g
    g = ft.ifft(g, overwrite_x=True, workers=1)
    residual = np.max(np.abs(g.real[sl] - (main-signed/2-correction)) / n)
    if residual > 1e-9:
        raise ArithmeticError(("identity", k, residual))
    del g
    # A deterministic prefix upper bound without checking complements.
    ppbound = np.cumsum(pp)[sl]*ln
    raw = (main - abs_sum/2 - ppbound)/n
    cs = (main - np.sqrt(shape*energy)/2 - ppbound)/n
    exact_pp = (main - abs_sum/2 - correction)/n
    def bad(y):
        bad_n = n[y <= 0]
        return (int(len(bad_n)), int(bad_n[-1]) if len(bad_n) else 0)
    row = dict(k=k, count=t, residual=float(residual),
               E_log_over_n2=summary(energy*ln/n**2, n),
               E_random_scale=summary(energy/(n**1.5*ln), n),
               unweighted_prefix=summary(plain*ln**3/n**2, n),
               B_over_n=summary(abs_sum/n, n), M_over_n=summary(main/n, n),
               raw_bad=bad(raw), cs_bad=bad(cs), exact_pp_bad=bad(exact_pp),
               raw_min=float(raw.min()), cs_min=float(cs.min()),
               raw_worst=int(n[raw.argmin()]), cs_worst=int(n[cs.argmin()]))
    return row


def direct_center(n, mu, theta):
    """All tail maxima, and an independent direct check of weighted sums."""
    energy = 0.
    max_energy = 0.
    first_ratio = 0.
    main = 0.
    upper = 0.
    abs_weight = 0.
    for d in range(1, math.isqrt(n)+1, 2):
        stop = (n-3)//d
        m0 = d+2
        if stop < m0:
            continue
        if not (stop & 1):
            stop -= 1
        p0 = (n-d*stop)//2
        # Ascending p gives descending m.
        a = theta[p0:(n-d*m0)//2+1:d]
        s = mu[stop:m0-1:-2] * a
        assert len(s) == (stop-m0)//2+1
        tail = np.cumsum(s)
        mx = max(float(tail.max()), -float(tail.min()))
        max_energy += d*mx*mx
        if d == 1:
            first_ratio = mx/n
        z = np.log(np.arange(stop, m0-1, -2, dtype=np.float64)/d)
        w = float(s @ z)
        energy += d*w*w
        abs_weight += abs(w)
        if mu[d]:
            main += float(a @ z)*int(mu[d])/2
        upper += math.log(n/(d*d))**2/d
    assert abs_weight <= math.sqrt(max_energy*upper) + 1e-7*n
    l = math.log(n)
    return (max_energy*l**3/n**2, energy*l/n**2, first_ratio,
            max_energy/n**1.5/l, main/n, abs_weight/n, math.sqrt(max_energy*upper)/n)


def tail_block(k, count):
    x = 2**k
    mu, theta, primes = arithmetic(x)
    if count >= x//4:
        centers = np.arange(x//2+2, x+1, 2, dtype=np.int64)
    else:
        rng = np.random.default_rng(7190200+k)
        centers = 2*rng.choice(x//4, count, replace=False)+x//2+2
        # Include powers of two and large multiples of two primorials.
        specials = [x] + [x//b*b for b in (2310, 30030) if x//b*b > x//2]
        centers = np.unique(np.concatenate((centers, specials)))
    names = ("tail_ratio", "E_log_over_n2", "d1_ratio", "tail_random_scale",
             "M_over_n", "B_over_n", "CS_over_n")
    table = np.array([direct_center(int(n), mu, theta) for n in centers])
    row = dict(k=k, count=len(centers))
    for i, name in enumerate(names):
        row[name] = summary(table[:,i], centers)
    return row


if __name__ == "__main__":
    import json
    mode = sys.argv[1]
    assert mode in ("fft", "tail")
    start = time.perf_counter()
    for k in range(int(sys.argv[2]), int(sys.argv[3])+1):
        begin = time.perf_counter()
        row = fft_block(k) if mode == "fft" else tail_block(k, int(sys.argv[4]))
        row["seconds"] = round(time.perf_counter()-begin, 3)
        row["cumulative"] = round(time.perf_counter()-start, 3)
        print(json.dumps(row, ensure_ascii=True), flush=True)
        gc.collect()
