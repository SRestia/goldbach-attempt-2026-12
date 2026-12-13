"""Integer and rational bounds on the sieve constants.
Optional diagnostic: python -B round2_products.py 14 22
"""
import os
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[name] = "1"
os.environ["TEMP"] = os.environ["TMP"] = os.getcwd()
import math
import sys
import json
from fractions import Fraction


def constants():
    B = 100000
    Q = 10**14
    top = B*13//2
    old = [0]*B+[Q]*(top-B+1)
    upper = []
    for j in range(2,7):
        new = [0]*(top+1)
        for i in range(j*B+1,top+1):
            den = i-B-1
            new[i] = new[i-1]+(old[i-B]+den-1)//den
        upper.append(Fraction(new[top], Q))
        old = new
    assert upper[0] < Fraction(1705,1000)
    assert upper[1] < Fraction(822,1000)
    assert sum(upper[2:]) < Fraction(124,1000)
    th = Fraction(499,1000)
    arg = th*Fraction(13,2)-1
    v = (arg-1)/(arg+1)
    assert 0 < v < 1
    log_lower = 2*sum(v**(2*i+1)/(2*i+1) for i in range(14))
    margin = 2/th*(log_lower-Fraction(124,1000))-Fraction(268,100)
    assert margin > Fraction(61631,10**6)
    return dict(grid=B, denominator=Q, upper_numerators=[int(x*Q) for x in upper],
                margin_floor_millionths=int(margin*10**6))


def diagnostics(k):
    import numpy as np
    from scipy import fft
    x = 1 << k
    z = 2
    while z**13 < x*x:
        z += 1
    # z is the smallest integer at least X^(2/13).
    flags = np.ones(x+1, dtype=bool)
    flags[:2] = False
    for t in range(2,math.isqrt(x)+1):
        if flags[t]:
            flags[t*t::t] = False
    primes = np.flatnonzero(flags)
    primes = primes[1:]
    theta = np.zeros(x//2)
    theta[primes//2] = np.log(primes)
    tr = fft.rfft(theta, x, workers=1)
    del theta
    # At odd numbers n=2i+1, c=0..6 for allowed squarefree products;
    # c>=10 signals an excluded small factor or a repeated factor.
    c = np.zeros(x//2, dtype=np.uint8)
    for p0 in primes:
        p = int(p0)
        if p < z:
            c[p//2::p] = 10
        else:
            c[p//2::p] += 1
            if p*p < x:
                c[(p*p)//2::p*p] = 10
    # Truncated twin constant.  The omitted relative product error is O(1/X).
    cn = 2*np.prod(1.-1./(primes-1.)**2)
    sf = np.full(x//2, cn)
    for p0 in primes:
        p = int(p0)
        if p > x//2:
            break
        sf[p-1::p] *= (p-1.)/(p-2.)
    n = np.arange(x//2+2,x+1,2)
    scale = np.log(n)/n/sf[x//4:]
    results = {}
    for j in range(1,7):
        f = fft.rfft((c==j).astype(float), x, workers=1)
        f *= tr
        val = fft.irfft(f, x, overwrite_x=True, workers=1)[x//4:x//2]*scale
        t = int(np.argmax(val))
        results[str(j)] = dict(median=float(np.median(val)), maximum=float(val[t]),
                               at=int(n[t]), minimum=float(np.min(val)))
        if j in (2,3):
            results[str(j)]["above"] = int(np.count_nonzero(val > (1.8 if j==2 else .88)))
    return dict(k=k, zceil=z, count=len(n), shape=results)


if __name__ == "__main__":
    print(json.dumps(constants()), flush=True)
    if len(sys.argv)>1:
        for k in range(int(sys.argv[1]), int(sys.argv[2])+1):
            print(json.dumps(diagnostics(k)), flush=True)
