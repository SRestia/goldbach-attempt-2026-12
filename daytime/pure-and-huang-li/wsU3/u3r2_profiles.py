"""Exact modular convolution for the distribution condition in Section 1.

From wsU3 run D:/anaconda/python.exe -I -B u3r2_profiles.py --help.
Only the round-two companion source is loaded. No external data.
"""
import argparse
from fractions import Fraction
import json
from math import isqrt
from runpy import run_path
import time

from numba import njit
import numpy as np

api = run_path('u3r2_finite.py')
SCALE = api['SCALE']
Q = 2**18
LOW = 181704
HIGH = 181705


def verify_constants():
    api['check_moduli']()
    v = 2*sum(Fraction(1, (2*j+1)*3**(2*j+1)) for j in range(20))
    assert Fraction(LOW,Q) < v and v+Fraction(1,3**40) < Fraction(HIGH,Q)
    limit = 100000
    pp = api['sieve'](limit)[0]
    num, den = 2, 1
    for p in range(3, limit+1, 2):
        if pp[p]:
            num *= p*(p-2)
            den *= (p-1)**2
    assert num*10000 < den*13204
    assert num*(limit-1)*10000 > den*limit*13203


@njit(cache=False)
def prep(x, prime, z):
    # Odd m=2i+1, stored as k*100 + floor(log2(P^-(m))).
    least = np.zeros(x//2, np.int32)
    for p in range(3, x+1, 2):
        if prime[p]:
            for n in range(p, x+1, 2*p):
                if least[n//2] == 0:
                    least[n//2] = p
    tags = np.zeros(x//2, np.int16)
    for m in range(3,x,2):
        p = least[m//2]
        if p < z:
            continue
        k, n = 0, m
        while n > 1 and k <= 3:
            n //= least[n//2]
            k += 1
        if 2 <= k <= 3 and n == 1:
            j = 0
            while 2**(j+1) <= p:
                j += 1
            tags[m//2] = k*100+j
    slo = np.full(x//2+1, (13203*Q)//10000, np.int64)
    shi = np.full(x//2+1, (13204*Q+9999)//10000, np.int64)
    for p in range(3,x//2+1,2):
        if prime[p]:
            for i in range(p,x//2+1,p):
                slo[i] = slo[i]*(p-1)//(p-2)
                shi[i] = (shi[i]*(p-1)+p-3)//(p-2)
    return tags, slo[x//4+1:].copy(), shi[x//4+1:].copy()


def convolution(v, w):
    # Both nonnegative. A single NTT is used only when a coefficient
    # upper bound is strictly below the modulus.
    p, gen = api['NTT_PRIMES'][0]
    assert len(v) == len(w)
    w = w.astype(np.int64, copy=False)
    assert int(v.min())>=0 and int(w.min())>=0 and int(w.max())<=1
    if min(int(v.sum(dtype=np.int64)), int(w.sum(dtype=np.int64))*int(v.max())) < p:
        return api['convolution_part'](v, w, p, gen)
    # main_lower expects a vector supported on odd indices.
    odd = np.zeros(2*len(v), np.int32)
    odd[1::2] = v
    assert int(v.sum(dtype=np.int64)) < 2**50
    return api['main_lower'](odd, w)


def run(power):
    assert 12 <= power <= 25
    start = time.perf_counter()
    x = 1 << power
    z = 2
    while z**6 < x:
        z += 1
    pp = api['sieve'](x)[0]
    tags, slo, shi = prep(x, pp, z)
    vl, vh = api['log_bounds'](x)
    vl = vl[1::2]*pp[1::2]
    vh = vh[1::2]*pp[1::2]
    sample = np.unique(np.linspace(x//4, x//2-1, 5, dtype=np.int64))
    size = x//4
    Dlo = np.zeros(size, dtype=np.int64)
    Dhi = np.zeros(size, dtype=np.int64)
    counts = {}
    for tag in sorted(set(int(v) for v in np.unique(tags) if v)):
        select = (tags == tag).astype(np.int8)
        count = np.cumsum(select, dtype=np.int64)[size:]
        # N=2j+2, so odds < N are the indices <=j.
        a = convolution(vl, select)[size:].copy()
        b = convolution(vh, select)[size:].copy()
        for j in sample:
            assert int(a[j-size]) == int(np.dot(vl[:j+1].astype(np.int64), select[j::-1]))
            assert int(b[j-size]) == int(np.dot(vh[:j+1].astype(np.int64), select[j::-1]))
        assert int(count.max())*int(shi.max())*SCALE < 2**61
        assert int(b.max())*HIGH < 2**61
        low = a*LOW-count*shi*SCALE
        high = b*HIGH-count*slo*SCALE
        Dlo += np.maximum(0, np.maximum(low, -high)) // Q
        Dhi += (np.maximum(high, -low)+Q-1) // Q
        counts[str(tag)] = int(count[-1])
    assert np.all(Dhi>=Dlo)
    evens = np.arange(x//2+2,x+1,2,dtype=np.int64)
    assert int(Dhi.max())*power*HIGH*10 < 2**63
    assert int(shi.max())*x*SCALE < 2**63
    num_l, den_l = Dlo*power*LOW, shi*evens*SCALE
    num_u, den_u = Dhi*power*HIGH, slo*evens*SCALE
    assert np.all(num_l<=num_u) and np.all(den_l>=den_u)
    passed = int((10*num_u<=den_u).sum())
    failed = int((10*num_l>den_l).sum())
    i1 = int(np.argmax(num_l/den_l))
    i2 = int(np.argmax(num_u/den_u))
    # Direct test of the weaker aggregate sufficient condition.
    tot = convolution(pp[1::2], (tags>0).astype(np.int8))[size:]
    # Remove p<z, as in T_k.
    for p in range(3,z,2):
        if pp[p]:
            tot -= (tags[(evens-p)//2] > 0)
    # L=power*log 2. Down-round and up-round L^2 in units of 1/Q.
    l2_low = (power*LOW)**2//Q
    l2_high = ((power*HIGH)**2+Q-1)//Q
    assert int(tot.max())*100*l2_high<2**63
    assert 241*int(shi.max())*x<2**63
    good = int((100*tot*l2_high<=241*slo*evens).sum())
    bad = int((100*tot*l2_low>241*shi*evens).sum())
    return dict(X=x,z_ceil=z,centers=size,bin_counts=counts,passed=passed,
                failed=failed,uncertain=size-failed-passed,
                max_lower=float(num_l[i1]/den_l[i1]),N_lower=int(evens[i1]),
                max_upper=float(num_u[i2]/den_u[i2]),N_upper=int(evens[i2]),
                median_upper=float(np.median(num_u/den_u)),
                aggregate_passed=good,aggregate_failed=bad,
                aggregate_uncertain=size-good-bad,seconds=round(time.perf_counter()-start,3))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--powers', type=int, nargs='+', default=[12,14,16])
    ap.add_argument('--record',action='store_true')
    args = ap.parse_args()
    verify_constants()
    fh = open('u3r2_profiles.jsonl','x',encoding='ascii') if args.record else None
    try:
        for k in args.powers:
            line = json.dumps(run(k))
            if fh:
                print(line, file=fh, flush=True)
            print(line, flush=True)
    finally:
        if fh:
            fh.close()
