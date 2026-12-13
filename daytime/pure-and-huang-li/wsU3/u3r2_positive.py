"""Ji-Lab U3. True prime counts with even, squarefree composite quotient.
Run with D:/anaconda/python.exe -I -B u3r2_positive.py --help in wsU3.
No external data and no disk cache. All threshold comparisons use integers.
"""
import argparse
from fractions import Fraction
import json
import math
from runpy import run_path
import time
import numpy as np
from numba import njit, prange, set_num_threads

pr = run_path("u3r2_profiles.py")
api = pr['api']
SCALE, U, K, R = api['SCALE'], 2**15, 2**30, 2**20
assert api['SS_UNIT'] == 2*U


def cutoff(x):
    n = int(x**.49)
    while (n+1)**100 <= x**49:
        n += 1
    while n**100 > x**49:
        n -= 1
    return n


def initial():
    j = 100000
    primes = api['sieve'](j)[0]
    a,b = 1,1
    for p in range(3,j+1,2):
        if primes[p]:
            t = p*(p-1)
            a *= t-1
            b *= t
    # Tail >=1-sum_{n>j}1/(n(n-1)).
    return (K*a*(j-1))//(j*b), (K*a+b-1)//b


@njit(cache=False)
def factors(x, prime, lo, hi):
    u = np.full(x//2+1,lo,np.int64)
    v = np.full(x//2+1,hi,np.int64)
    for p in range(3,x//2+1,2):
        if prime[p]:
            d = p*(p-1)-1
            for i in range(p,x//2+1,p):
                u[i] += u[i]//d
                v[i] += (v[i]+d-1)//d
    return u[x//4+1:].copy(), v[x//4+1:].copy()


def parameters(bmax, prime, power):
    phi = np.zeros(bmax+1,np.int64)
    lc = np.zeros(bmax+1,np.int64)
    hc = np.zeros(bmax+1,np.int64)
    for b in range(1,bmax+1,2):
        f = b
        e = Fraction(1)
        for p in range(3,b+1,2):
            if prime[p] and b%p==0:
                f = f//p*(p-1)
                e *= Fraction((p*p-1)*(p-1), p*(p*(p-1)-1))
        phi[b] = f
        lc[b] = int(R*e)
        hc[b] = math.ceil(R*e)
    lo,hi = api['log_bounds'](bmax)
    # 2*SCALE*log_2(sqrt(X)/b), rounded outwards.
    return phi,lc,hc,np.maximum(0,power*SCALE-2*hi),power*SCALE-2*lo


@njit(parallel=True,cache=False)
def calc(x, odd, mu, counts, aa, bb, phi, lc, hc, wl, wh, tile):
    total = x//4
    lower = np.zeros(total,np.int64)
    upper = np.zeros(total,np.int64)
    first_branch = np.zeros(total,np.int64)
    for rect in prange((total+tile-1)//tile):
        start = np.int64(rect)*tile
        width = min(total-start,tile)
        n0 = x//2+2+2*start
        n1 = n0+2*(width-1)
        area = np.zeros(tile,np.int32)
        for b in range(1,len(phi),2):
            for i in range(width):
                area[i] = 0
            for d in range(3,(n1-3)//b+1,2):
                if mu[d]!=1:
                    continue
                ofs = (n0-b*d-1)//2
                for i in range(max(0,1-ofs),width):
                    area[i] += odd[ofs+i]
            den = phi[b]*(K//U)
            for i in range(width):
                j = start+i
                if math.gcd(n0+2*i,b)!=1:
                    continue
                a = ((aa[j]*lc[b])//R)*counts[j]//den
                c = (((bb[j]*hc[b]+R-1)//R)*counts[j]+den-1)//den
                z = 2*U*np.int64(area[i])
                lower[j] += max(0,z-c,a-z)*wl[b]
                upper[j] += max(c-z,z-a)*wh[b]
                if b==1:
                    first_branch[j] = upper[j]
    return lower,upper,first_branch


def run(power, constants, threads, checks):
    assert 12<=power<=23 and 1<=threads<=8
    set_num_threads(threads)
    now = time.perf_counter()
    x = 1<<power
    cut = cutoff(x)
    prime,mu = api['sieve'](x)
    evens = np.arange(x//2+2,x+1,2,dtype=np.int64)
    # pi(N)=pi(N-1) as all centers are even and >2.
    counts = np.cumsum(prime,dtype=np.int64)[evens]
    aa,bb = factors(x,prime,*constants)
    pars = parameters(cut,prime,power)
    phi,lc,hc,wl,wh = pars
    assert np.all(aa<=bb) and int(bb.max())<2*K and int(hc.max())<2*R
    assert 4*K*x<2**63
    # Trivial absolute bound covering all accumulations.
    assert (10+math.ceil(math.log(x))*20)*U*x*power*SCALE < 2**63
    low,high,base = calc(x,prime[1::2].copy(),mu,counts,aa,bb,*pars,4096)
    assert np.all((0<=low)&(low<=high))
    assert np.all(base<=high)
    seconds = time.perf_counter()-now
    for i in np.unique(np.linspace(0,x//4-1,checks,dtype=np.int64)):
        n = int(evens[i])
        v = w = 0
        for b in range(1,cut+1,2):
            if math.gcd(n,b)>1:
                continue
            z = 2*U*sum(1 for d in range(3,(n-3)//b+1,2)
                        if mu[d]==1 and prime[n-b*d])
            den = int(phi[b])*(K//U)
            a = (int(aa[i])*int(lc[b])//R)*int(counts[i])//den
            c = (((int(bb[i])*int(hc[b])+R-1)//R)*int(counts[i])+den-1)//den
            v += int(wl[b])*max(0,z-c,a-z)
            w += int(wh[b])*max(z-a,c-z)
        assert (v,w)==(int(low[i]),int(high[i]))
    # Use 0.480 < log(2)^2 < 0.481. Singular series in units 2U.
    _,slo,shi = pr['prep'](x,prime,4)
    assert pr['Q']%(2*U)==0
    f = pr['Q']//(2*U)
    slo = slo//f
    shi = (shi+f-1)//f
    assert int(high.max())*481*power < 2**63
    assert int(shi.max())*x*SCALE*1000<2**63
    nl,nu = low*480*power, high*481*power
    dl,du = evens*shi*SCALE*1000, evens*slo*SCALE*1000
    assert np.all(nl<=nu) and np.all(dl>=du)
    a = int((nl/dl).argmax())
    b = int((nu/du).argmax())
    passes = int((nu<=evens*slo*SCALE*900).sum())
    fails = int((nl>evens*shi*SCALE*900).sum())
    return dict(X=x,B=cut,centers=len(evens),passed=passes,failed=fails,
                uncertain=len(evens)-passes-fails,N_lower=int(evens[a]),
                max_lower=float(nl[a]/dl[a]),N_upper=int(evens[b]),max_upper=float(nu[b]/du[b]),
                median_upper=float(np.median(nu/du)),max_base=float((base*481*power/du).max()),
                seconds=round(seconds,3),checks=checks)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--powers',type=int,nargs='+',default=[12,15])
    ap.add_argument('--threads',type=int,default=2)
    ap.add_argument('--check',type=int,default=3)
    ap.add_argument('--record',action='store_true')
    args = ap.parse_args()
    pr['verify_constants']()
    assert 480*pr['Q']**2 < 1000*pr['LOW']**2 < 1000*pr['HIGH']**2 < 481*pr['Q']**2
    constants = initial()
    out = open('u3r2_positive.jsonl','x',encoding='ascii') if args.record else None
    try:
        for k in args.powers:
            line = json.dumps(run(k,constants,args.threads,args.check))
            if out:
                print(line,file=out,flush=True)
            print(line,flush=True)
    finally:
        if out:
            out.close()
