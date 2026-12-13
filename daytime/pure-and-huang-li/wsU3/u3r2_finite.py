"""Ji-Lab U3 round two. Exact integer certificates for a cofactor estimate.

Run inside wsU3 with D:/anaconda/python.exe -I -B u3r2_finite.py --help.
No network, no JIT disk cache. JSON lines go to stdout only.
"""
import argparse
import json
import math
import time

import numpy as np
from numba import njit, prange, set_num_threads


SCALE = 512
GRID = 4096
SS_UNIT = 65536
NTT_PRIMES = ((2013265921, 31), (1811939329, 13))


def exact_b(x):
    """floor(x^(13/25))."""
    y = int(x**0.52)
    while (y+1)**25 <= x**13:
        y += 1
    while y**25 > x**13:
        y -= 1
    return y


@njit(cache=False)
def sieve(x):
    prime = np.ones(x+1, dtype=np.int8)
    prime[0] = prime[1] = 0
    mu = np.ones(x+1, dtype=np.int8)
    mu[0] = 0
    for p in range(2, x+1):
        if prime[p]:
            for t in range(p*p, x+1, p):
                prime[t] = 0
            for t in range(p, x+1, p):
                mu[t] = -mu[t]
            for t in range(p*p, x+1, p*p):
                mu[t] = 0
    return prime, mu


def log_bounds(x):
    """lo[b] <= SCALE*log2(b) <= hi[b], with no floating point log."""
    lut = np.array([max(0, (t**SCALE).bit_length()-1)
                    for t in range(2*GRID+1)], dtype=np.int32)
    lo = np.zeros(x+1, dtype=np.int32)
    hi = np.zeros(x+1, dtype=np.int32)
    for shift in range(x.bit_length()):
        start = GRID << shift if shift else 1
        end = min(x+1, (2*GRID) << shift)
        if start >= end:
            break
        ids = np.arange(start, end, dtype=np.int32) >> shift
        lo[start:end] = lut[ids] + shift*SCALE
        hi[start:end] = lut[ids+int(shift>0)] + shift*SCALE + 1
    return lo, hi


@njit(cache=False)
def type_one(x, cut, lo, hi, prime, mu):
    # Odd m: d=1 for b<=cut, plus b>cut, subtract odd proper powers.
    k = np.zeros(x//2, dtype=np.int64)
    for b in range(3, cut+1, 2):
        k[b//2] = lo[b]
    for d in range(1, x//(cut+1)+1, 2):
        if mu[d] == 0:
            continue
        for b in range((cut+1) | 1, x//d+1, 2):
            if mu[d] == 1:
                k[b*d//2] += lo[b]
            else:
                k[b*d//2] -= hi[b]
    p = 3
    while p*p <= x:
        if prime[p]:
            pp = p*p
            while pp <= x:
                k[pp//2] -= hi[p]
                pp *= p
        p += 2
    return k


def check_moduli():
    for q, gen in NTT_PRIMES:
        assert all(q % t for t in range(2, math.isqrt(q)+1))
        n = q-1
        t = 2
        while n > 1:
            if n % t == 0:
                assert pow(gen, (q-1)//t, q) != 1
                while n % t == 0:
                    n //= t
            t += 1
    # For the singular series use all primes through J and the product over
    # ALL integer denominators >=J as a rigorous lower bound for the tail.
    J = 20000
    pp = sieve(J)[0]
    num, den = 2*(J-1), J
    for p in range(3,J+1,2):
        if pp[p]:
            num *= (p-1)**2-1
            den *= (p-1)**2
    assert 25*num > 33*den


@njit(cache=False)
def singular_lower(x, prime):
    # Each entry corresponds to N=2*i. Round down at every step.
    s = np.full(x//2+1, (33*SS_UNIT)//25, dtype=np.int64)
    for p in range(3, x//2+1, 2):
        if prime[p]:
            for i in range(p, x//2+1, p):
                s[i] = s[i]*(p-1)//(p-2)
    return s[x//4+1:]


@njit(cache=False)
def ntt_forward(x, roots, q):
    # Decimation in frequency, bit-reversed output.
    m = len(x)
    while m >= 2:
        h = m//2
        for i in range(0, len(x), m):
            for j in range(i, i+h):
                a, b = x[j], x[j+h]
                s, t = a+b, a-b
                x[j] = s - q if s >= q else s
                x[j+h] = ((t+q if t < 0 else t) * roots[h+j-i]) % q
        m = h


@njit(cache=False)
def ntt_inverse(x, invroots, q, inv):
    m = 2
    while m <= len(x):
        h = m//2
        for i in range(0, len(x), m):
            for j in range(i, i+h):
                a = x[j]
                b = (x[j+h]*invroots[h+j-i]) % q
                s, t = a+b, a-b
                x[j] = s - q if s >= q else s
                x[j+h] = t + q if t < 0 else t
        m *= 2
    for i in range(len(x)):
        x[i] = (x[i]*inv) % q


@njit(cache=False)
def fill_roots(out, h, root, q):
    out[h] = 1
    for i in range(h+1, 2*h):
        out[i] = out[i-1]*root % q


def roots_for(n, q, gen):
    out = np.empty(n, dtype=np.int64)
    h = 1
    while h < n:
        fill_roots(out, h, pow(gen, (q-1)//(h*2), q), q)
        h *= 2
    return out


def convolution_part(v, k, q, gen):
    n = 2*len(v)
    assert (q-1) % n == 0 and n & (n-1) == 0 and len(k)==len(v)
    roots = roots_for(n, q, gen)
    a, b = np.zeros(n, dtype=np.int64), np.zeros(n, dtype=np.int64)
    a[:n//2] = v
    b[:n//2] = k % q
    ntt_forward(a, roots, q)
    ntt_forward(b, roots, q)
    del roots
    a *= b
    a %= q
    del b
    roots = roots_for(n, q, pow(gen, -1, q))
    ntt_inverse(a, roots, q, pow(n, -1, q))
    return a[:n//2].copy()


def main_lower(prime, coeff):
    # For N=2i+2, the two odd indices add to i. The even row p=2
    # is omitted throughout, as it never contributes for N>4.
    v = prime[1::2]
    (p,g), (q,h) = NTT_PRIMES
    assert int(np.abs(coeff).sum()) < p*q//2
    a = convolution_part(v, coeff, p, g)
    b = convolution_part(v, coeff, q, h)
    t = ((b-a) % q * pow(p, -1, q)) % q
    result = a+p*t
    result[result>p*q//2] -= p*q
    return result


@njit(parallel=True, cache=False)
def absolute_errors(x, cut, pp, mu, hi, tile):
    # For an even N > X/2 and odd p=N-bd, both b,d must be odd.
    # Row j is N=X/2+2+2j. No summand has a prime complement.
    total = x//4
    penalty = np.zeros(total, dtype=np.int64)
    energy = np.zeros(total, dtype=np.int64)
    absolute = np.zeros(total, dtype=np.int64)
    for block in prange((total+tile-1)//tile):
        first = np.int64(block)*tile
        width = min(tile, total-first)
        n0 = x//2+2+2*first
        n1 = n0+2*(width-1)
        buf = np.zeros(tile, dtype=np.int32)
        for b in range(3, cut+1, 2):
            for i in range(width):
                buf[i] = 0
            for d in range(3, (n1-3)//b+1, 2):
                sign = mu[d]
                if sign == 0:
                    continue
                offset = (n0-b*d-1)//2
                start = max(0, 1-offset)
                if sign > 0:
                    for i in range(start, width):
                        buf[i] += pp[offset+i]
                else:
                    for i in range(start, width):
                        buf[i] -= pp[offset+i]
            for i in range(width):
                z = abs(np.int64(buf[i]))
                penalty[first+i] += z*hi[b]
                absolute[first+i] += z
                energy[first+i] += b*z*z
    return penalty, absolute, energy


def direct(n, cut, prime, mu, lo, hi, k):
    plus = sum(int(k[(n-p)//2]) for p in range(3, n, 2) if prime[p])
    loss = ab = second = 0
    for b in range(3, cut+1, 2):
        val = abs(sum(int(mu[d]) for d in range(3, (n-3)//b+1, 2)
                      if prime[n-b*d]))
        loss += int(hi[b])*val
        ab += val
        second += b*val*val
    truth = sum(int(hi[n-p]) for p in range(3, n, 2)
                if prime[p] and prime[n-p])
    assert plus-loss <= truth
    return plus, loss, ab, second


def run(power, threads, tile, test_count):
    start = time.perf_counter()
    x = 1 << power
    assert 8 <= power <= 26 and 0 < threads <= 12
    set_num_threads(threads)
    cut = exact_b(x)
    prime, mu = sieve(x)
    lo, hi = log_bounds(x)
    coeff = type_one(x, cut, lo, hi, prime, mu)
    main = main_lower(prime, coeff)[x//4:].copy()
    prep = time.perf_counter()-start
    loss, ab, energy = absolute_errors(x, cut, prime[1::2].copy(), mu, hi, tile)
    elapsed = time.perf_counter()-start
    for j in np.unique(np.linspace(0,x//4-1,test_count,dtype=np.int64)):
        n = x//2+2+2*int(j)
        assert direct(n,cut,prime,mu,lo,hi,coeff) == (
            int(main[j]), int(loss[j]), int(ab[j]), int(energy[j]))
    margin = main-loss
    evens = np.arange(x//2+2, x+1, 2, dtype=np.int64)
    # Use log 2 < 7/10 and log N <= power*log 2. Thus H < N/log N
    # follows from 49 * power * loss < 100*SCALE*N.
    ratio_num = 49 * power * loss
    ratio_den = 100 * SCALE * evens
    ss = singular_lower(x, prime)
    # Upper bound for H(N)*log N/(S(N)*N), using log(2)^2 < 481/1000.
    assert int(loss.max())*481*int(hi.max()) < 2**63
    assert 1000*int(ss.max())*x*4 < 2**63
    num = loss * 481 * hi[evens]
    den = 1000 * ss * evens * (SCALE**2//SS_UNIT)
    worst = int((num/den).argmax())
    im = int(margin.argmin())
    ih = int((ratio_num/ratio_den).argmax())
    ia = int(ab.argmax())
    ie = int(energy.argmax())
    # Maxima are cross-checked with integer cross products in Python.
    for idx in np.flatnonzero(num/den >= (num[worst]/den[worst])*(1-1.e-12)):
        if int(num[idx])*int(den[worst]) > int(num[worst])*int(den[idx]):
            worst = int(idx)
    return dict(X=x, B=cut, centers=len(evens), main_min=int(main.min()),
                nonpositive=int((margin<=0).sum()), min_margin=int(margin[im]),
                worst_N=int(evens[im]), worst_main=int(main[im]),
                worst_penalty=int(loss[im]),
                floor_G=int(-((-int(margin[im]))//(power*SCALE))),
                H_test_fails=int((ratio_num>=ratio_den).sum()),
                H_max_N=int(evens[ih]), H_max_num=int(ratio_num[ih]),
                H_max_den=int(ratio_den[ih]), H_max=float(ratio_num[ih]/ratio_den[ih]),
                scaled_fails_090=int((num>=900*ss*evens*4).sum()),
                scaled_fails_080=int((num>=800*ss*evens*4).sum()),
                scaled_fails_075=int((num>=750*ss*evens*4).sum()),
                scaled_N=int(evens[worst]), scaled_num=int(num[worst]),
                scaled_den=int(den[worst]), scaled_max=float(num[worst]/den[worst]),
                max_abs=int(ab[ia]), max_abs_N=int(evens[ia]),
                max_energy=int(energy[ie]), max_energy_N=int(evens[ie]),
                sum_penalty=int(loss.sum()), energy_sum=int(energy.sum()),
                seconds=round(elapsed,3), prep=round(prep,3), crosschecks=test_count)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--powers', type=int, nargs='+', default=[12,14,16])
    ap.add_argument('--threads', type=int, default=3)
    ap.add_argument('--tile', type=int, default=4096)
    ap.add_argument('--check', type=int, default=3)
    ap.add_argument('--record', action='store_true',
                    help='Create u3r2_scan.jsonl in the current directory.')
    args = ap.parse_args()
    check_moduli()
    outfile = open('u3r2_scan.jsonl','x',encoding='ascii') if args.record else None
    try:
        for power in args.powers:
            row = json.dumps(run(power, args.threads, args.tile, args.check))
            if outfile:
                print(row, file=outfile, flush=True)
            print(row, flush=True)
    finally:
        if outfile:
            outfile.close()
