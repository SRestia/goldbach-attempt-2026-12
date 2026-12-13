"""Independent second pass on the maximal sums in H and HN.

python -B round2_normalized.py 10 22 round2_normalized.jsonl
Single CPU thread. Logs are enclosed by integer endpoints, without floats.
"""
import os
os.environ['TEMP'] = os.environ['TMP'] = os.getcwd()
for key in ('NUMBA_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key] = '1'
import math
import sys
import json
import time
import numpy as np
from numba import njit
from round2_product_cert import primes_to, twin_constant
from round2_certify import log_part, F

# For n<=2^22, Q2 * log n differs from the rounded value by < 1.
Q2 = 1 << 17
R = 256
Z = 10**16


@njit(cache=False)
def odd_logs(n):
    v = np.zeros(n+1,dtype=np.int32)
    l2 = log_part(1,3)
    k = 0
    a = 1
    for m in range(1,n+1):
        if m == 2*a:
            k += 1
            a *= 2
        v[m] = (k*l2+log_part(m-a,m+a)+(F//Q2//2))//(F//Q2)
    return v


def init(x):
    primes = primes_to(x)
    mu = np.ones(x+1,dtype=np.int8)
    mu[0] = 0
    pi = np.zeros(x+1,dtype=np.int32)
    # Independent Mobius implementation (linear divisor recursion on primes).
    rem = np.arange(x+1,dtype=np.int32)
    for p0 in primes:
        p = int(p0)
        if p*p > x:
            break
        mu[p::p] *= -1
        mu[p*p::p*p] = 0
        rem[p::p] //= p
    mu[rem>1] *= -1
    del rem
    primes = primes[1:]
    pi[primes] = 1
    np.cumsum(pi,out=pi)
    l = odd_logs(x)
    return primes, pi, l, l[primes], mu


@njit(cache=False)
def local(x, primes):
    num = np.ones(x//4,dtype=np.int32)
    den = np.ones(x//4,dtype=np.int32)
    phi = np.arange(x//4+1,x//2+1,dtype=np.int32)
    for t in primes:
        p = np.int64(t)
        if p > x//2:
            break
        for i in range((x//4//p+1)*p-x//4-1,x//4,p):
            num[i] *= p-1
            den[i] *= p-2
            phi[i] -= phi[i]//p
    return num, den, phi


@njit(cache=False)
def max_block(lo, hi, primes, pi, l, lp, mu):
    sz = hi-lo+1
    lower = np.zeros(sz,dtype=np.int64)
    upper = np.zeros(sz,dtype=np.int64)
    d = 1
    while d*(d+2) <= 2*hi-3:
        curr = np.zeros(sz,dtype=np.int64)
        peak = np.zeros(sz,dtype=np.int64)
        top = (2*hi-3)//d
        if top%2 == 0:
            top -= 1
        for m in range(top,d,-2):
            sign = np.int64(mu[m])
            if sign == 0:
                continue
            y = d*m
            first = pi[max(0,2*lo-y-1)]
            last = pi[2*hi-y]
            shift = (y>>1)+1-lo
            for k in range(first,last):
                i = shift + (primes[k]>>1)
                val = curr[i]+sign*lp[k]
                curr[i] = val
                peak[i] = max(peak[i], abs(val))
        for i in range(sz):
            cnt = (lo+i)//d
            bot = max(0,(peak[i]-cnt)//(Q2//R))
            up = (peak[i]+cnt+Q2//R-1)//(Q2//R)
            if d*up > 4000000000 or up > 1100000000:
                raise ArithmeticError("product cap")
            lower[i] += d*bot*bot
            upper[i] += d*up*up
            if upper[i] > (1<<62):
                raise ArithmeticError("sum cap")
        d += 2
    return lower, upper


def block(k, data, tc, chunk=16384):
    primes, pi, l, lp, mu = data
    x = 1<<k
    a, b, phi = local(x, primes)
    step = x//4
    rec = dict(k=k,count=step,H_fail=0,H_unknown=[],HN_fail=0,HN_unknown=[],
               H_upper=0,H_lower=0,HN_upper=0,HN_lower=0)
    for start in range(0,step,chunk):
        lo = step+1+start
        hi = min(lo+chunk-1,x//2)
        lower,upper = max_block(lo,hi,*data)
        for i,(vl,vh) in enumerate(zip(lower,upper)):
            n = 2*(lo+i)
            off = i+start
            g = int(l[n])
            u0 = int(vl)*(g-1)**3
            u1 = int(vh)*(g+1)**3
            denom = R*R*Q2**3*n*n
            for code,lim in (("H",48),("HN",18)):
                if code == "H":
                    v0, v1, d0, d1 = u0, u1, denom, denom
                else:
                    scale = int(phi[off])*(int(b[off])*Z)**2
                    v0,v1 = u0*scale,u1*scale
                    d0 = denom*n*(int(a[off])*tc[1])**2
                    d1 = denom*n*(int(a[off])*tc[0])**2
                if v0 > lim*d0:
                    rec[code+"_fail"] += 1
                    rec[code+"_last_fail"] = n
                elif v1 > lim*d1:
                    rec[code+"_unknown"].append(n)
                high = (v1*100000+d1-1)//d1
                low = v0*100000//d0
                if high > rec[code+"_upper"]:
                    rec[code+"_upper"] = high
                    rec[code+"_max_n"] = n
                if low > rec[code+"_lower"]:
                    rec[code+"_lower"] = low
                    rec[code+"_lower_argmax"] = n
    return rec


if __name__ == "__main__":
    k0,k1 = map(int,sys.argv[1:3])
    assert 10 <= k0 <= k1 <= 22
    tc = twin_constant()
    data = init(1<<k1)
    dest = open(sys.argv[3],"x",encoding="ascii") if len(sys.argv)>3 else None
    start = time.perf_counter()
    for k in range(k0,k1+1):
        begin = time.perf_counter()
        rec = block(k,data,tc)
        rec["seconds"] = round(time.perf_counter()-begin,3)
        rec["cumulative"] = round(time.perf_counter()-start,3)
        msg = json.dumps(rec)
        if dest is not None:
            print(msg,file=dest,flush=True)
        print(msg,flush=True)
    if dest is not None:
        dest.close()
