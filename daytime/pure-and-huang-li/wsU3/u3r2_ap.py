"""Ji-Lab U3. Prime modulus and rough quotient, exact interval certificates.

Run in wsU3 with D:/anaconda/python.exe -I -B u3r2_ap.py --help.
The optional JSON log is opened in exclusive creation mode.
"""
import argparse
import json
from runpy import run_path
import time

from numba import njit
import numpy as np

pr = run_path("u3r2_profiles.py")
api, Q, SCALE = pr["api"], pr["Q"], pr["SCALE"]
LOW, HIGH = pr["LOW"], pr["HIGH"]


@njit(cache=False)
def classify(x, pp, z, limit):
    # N=2i+2, only odd complements matter. All tags in [z,limit]
    # are prime, the tag 1 denotes the upper semiprime tail.
    tags = np.zeros(x//2, np.int32)
    for q in range(3,x,2):
        if q*q > x:
            break
        if pp[q]:
            for m in range(q*q,x,2*q):
                i = m//2
                if tags[i] == 0:
                    tags[i] = -1 if q < z else q if q <= limit else 1
    return tags


def forward(v, x, q, roots):
    a = np.zeros(x, np.int64)
    a[:x//2] = v
    api['ntt_forward'](a, roots, q)
    return a


def product(a, b, q, roots_inv, inv):
    c = (a*b) % q
    api['ntt_inverse'](c, roots_inv, q, inv)
    return c[len(c)//4:len(c)//2].copy()


@njit(cache=False)
def charge_kernel(x, pp, mu, lo, hi, power, left, right):
    # Universal upper bound for D_P in 2*SCALE units of log_2.
    cost = np.zeros(x//2, np.int64)
    for b in range(left | 1, right+1, 2):
        gap = max(power*SCALE-2*lo[b],2*hi[b]-power*SCALE)
        for d in range(1,x//b+1,2):
            m = b*d
            if mu[d] != 0 and pp[m]==0:
                cost[m//2] += gap
    for q in range(3,x+1,2):
        if q*q > x:
            break
        if pp[q]:
            m = q*q
            while m<=x:
                cost[m//2] += 2*hi[q]
                m *= q
    return cost


def complete(power,z,pp,tags,vl,cop_count,Dhi,tail,slo,evens,points,weighted=None):
    x, size = 1 << power, 1 << (power-2)
    good = (tags >= 0).astype(np.int8)
    good[:z//2] = 0
    small = vl.copy()
    small[:z//2] = 0
    rough = pr['convolution'](small,good)[size:].copy()
    # Coprime q counts have main term S(N). For q|N use
    # sum_{q|N} log q <= log N <= log X.
    if weighted is None:
        shi = pr['prep'](x,pp,z)[2]
        weighted = cop_count*shi
    norm = np.int64(power*HIGH*SCALE)
    assert int(rough.max())*LOW < 2**62
    assert int(weighted.max())*SCALE < 2**61
    assert int(Dhi.max()) < 2**61
    assert (int(tail.max())+1)*int(norm) < 2**61
    gap = rough*LOW-weighted*SCALE-Dhi-(tail+1)*norm
    ix = int(gap.argmin())
    bound = -((-gap)//norm)
    for j in points:
        assert rough[j-size] == np.dot(small[:j+1].astype(np.int64),good[j::-1])
        n = 2*j+2
        assert cop_count[j-size] == sum(1 for q in tags[:j+1].tolist() if q>=z and n%q)
        truth = np.dot(pp[1:n:2].astype(np.int64),pp[n-1:0:-2])
        assert bound[j-size] <= truth
    # Independent estimate for the B' central charge at delta=1/50.
    left, right = 1, api['exact_b'](x)
    while left**25 < x**12:
        left += 1
    lo,hi = api['log_bounds'](x)
    cost = charge_kernel(x,pp,api['sieve'](x)[1],lo,hi,power,left,right)
    dp = api['main_lower'](pp,cost)[size:].copy()
    for j in points:
        assert dp[j-size] == np.dot(pp[1:2*j+2:2].astype(np.int64),cost[j::-1])
    assert Q%(2*SCALE)==0
    assert int(dp.max())*power*481*(Q//(2*SCALE)) < 2**62
    assert int(slo.max())*x*1000 < 2**62
    num = dp*power*481*(Q//(2*SCALE))
    den = 1000*slo*evens
    ih = int((num/den).argmax())
    ceil = int(np.ceil((num[ih]/den[ih])*1000))
    # Certificate valid for every center, with no floating-point decision.
    assert ceil*int(slo.max())*x < 2**63
    assert np.all(num<=ceil*slo*evens)
    return dict(min_R=int(bound[ix]), min_gap=int(gap[ix]),den_R=int(norm),
                N_min_R=int(evens[ix]), nonpositive=int((gap<=0).sum()),
                Dp_upper_permille=ceil, Dp_max=float(num[ih]/den[ih]),N_Dp=int(evens[ih]))


@njit(cache=False)
def local_density(a,b,cursor,q,pp,n0):
    # Before q, keep exactly the local congruence restrictions at primes
    # less than q. At q itself all rows are 0 mod q on the complement.
    unit = (1<<30)//Q
    assert q<2500
    for p in range(cursor,q,2):
        if not pp[p]:
            continue
        d = (p-1)**2
        for j in range(len(a)):
            # Generic multiplier 1-1/(p-1)^2, or p/(p-1) when p|N.
            if (n0+2*j)%p:
                a[j] -= (a[j]+d-1)//d
                b[j] -= b[j]//d
            else:
                a[j] += a[j]//(p-1)
                b[j] += (b[j]+p-2)//(p-1)
    scale = unit*(q-1)
    return a*q//scale,(b*q+scale-1)//scale


def run(power, certify=False, local=False):
    # Each modulus row uses a range check before the NTT.
    assert 12 <= power <= 25
    start = time.perf_counter()
    x = 1 << power
    z, limit = 2, 1
    while z**8 < x:
        z += 1
    while (limit+1)**9 <= x**4:
        limit += 1
    pp = api['sieve'](x)[0]
    tags = classify(x,pp,z,limit)
    _, slo, shi = pr['prep'](x,pp,z)
    vl, vh = api['log_bounds'](x)
    vl = vl[1::2]*pp[1::2]
    vh = vh[1::2]*pp[1::2]
    mod, gen = api['NTT_PRIMES'][0]
    assert (mod-1)%x == 0
    roots = api['roots_for'](x,mod,gen)
    ri = api['roots_for'](x,mod,pow(gen,-1,mod))
    inv = pow(x,-1,mod)
    fl, fh = forward(vl,x,mod,roots), forward(vh,x,mod,roots)
    sample = np.unique(np.linspace(x//4,x//2-1,4,dtype=np.int64))
    size = x//4
    evens = np.arange(x//2+2,x+1,2,dtype=np.int64)
    Dlo, Dhi = np.zeros(size,np.int64), np.zeros(size,np.int64)
    Slo, Shi = Dlo.copy(), Dhi.copy()
    Blo, Bhi = Dlo.copy(), Dhi.copy()
    qs = [v for v in np.unique(tags).tolist() if v>=z]
    assert all(pp[q] and q<=limit for q in qs)
    if local:
        al = np.full(size,2<<30,np.int64)
        ah = al.copy()
        cursor = 3
    counts = {}
    cop_count = np.zeros(size,np.int64)
    weighted = np.zeros(size,np.int64) if local and certify else None
    assert int(shi.max())*x*SCALE < 2**62
    for ix, q in enumerate(qs):
        select = (tags == q).astype(np.int8)
        count = np.cumsum(select,dtype=np.int64)[size:]
        if int(count[-1])*int(vh.max()) < mod:
            ft = forward(select,x,mod,roots)
            a, b = (product(f,ft,mod,ri,inv) for f in (fl,fh))
        else:
            a, b = (pr['convolution'](v,select)[size:].copy() for v in (vl,vh))
        for j in sample:
            assert int(a[j-size]) == int(np.dot(vl[:j+1].astype(np.int64), select[j::-1]))
            assert int(b[j-size]) == int(np.dot(vh[:j+1].astype(np.int64), select[j::-1]))
        # Only q coprime to N. The excluded actual prime p must equal q.
        ok = evens % q != 0
        cop_count += ok*count
        if local:
            qlo,qhi = local_density(al,ah,cursor,q,pp,x//2+2)
            cursor = q
            assert int(count.max())*int(qhi.max())*SCALE < 2**61
        else:
            qlo,qhi = slo,shi
        if weighted is not None:
            weighted += count*qhi*ok
        low = (a*LOW-count*qhi*SCALE)*ok
        high = (b*HIGH-count*qlo*SCALE)*ok
        Dlo += np.maximum(0,np.maximum(low,-high))
        Dhi += np.maximum(high,-low)
        Slo += low
        Shi += high
        counts[str(q)] = int(count[-1])
        if ix+1==len(qs) or (q.bit_length()!=qs[ix+1].bit_length()):
            Blo += np.maximum(0,np.maximum(Slo,-Shi))
            Bhi += np.maximum(Shi,-Slo)
            Slo.fill(0)
            Shi.fill(0)
    assert np.all(Dhi>=Dlo) and np.all(Bhi>=Blo)
    # For the upper tail count only z<=p<=N-z. Every tagged m is >=z.
    vv = pp[1::2].copy()
    vv[:z//2] = 0
    tail = pr['convolution'](vv,(tags==1).astype(np.int8))[size:]
    # All raw scaled costs are in units 1/(Q*SCALE).
    # L*D + L^2*tail, expressed in units of 1/Q and rounded outwards.
    def costs(dlo,dhi):
        assert int(dhi.max())//Q*power*HIGH < 2**61
        a = ((dlo//Q)*power*LOW)//SCALE
        b = (((dhi+Q-1)//Q)*power*HIGH+SCALE-1)//SCALE
        return a,b
    lo,hi = costs(Dlo,Dhi)
    blo,bhi = costs(Blo,Bhi)
    tl = ((power*LOW)**2//Q)*tail
    th = (((power*HIGH)**2+Q-1)//Q)*tail
    assert np.all(hi>=lo) and np.all(th>=tl)
    den_l,den_h = evens*shi, evens*slo
    def stats(low,high,factor):
        assert int(high.max())*factor < 2**63
        good = int((factor*high<=den_h).sum())
        bad = int((factor*low>den_l).sum())
        il,ih = int((low/den_l).argmax()),int((high/den_h).argmax())
        return dict(passed=good,failed=bad,uncertain=size-good-bad,
                    max_lower=float(low[il]/den_l[il]),max_upper=float(high[ih]/den_h[ih]),
                    N_lower=int(evens[il]),N_upper=int(evens[ih]),
                    median_upper=float(np.median(high/den_h)))
    extra = {}
    if certify:
        del roots,ri,fl,fh
        extra = complete(power,z,pp,tags,vl,cop_count,Dhi,tail,slo,evens,sample,weighted)
    return dict(X=x,z=z,limit=limit,centers=size,counts=counts,**extra,
                indiv_010=stats(lo,hi,10),dyadic_010=stats(blo,bhi,10),
                full_100=stats(lo+tl,hi+th,1),group_100=stats(blo+tl,bhi+th,1),
                tail_100=stats(tl,th,1),seconds=round(time.perf_counter()-start,3))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--powers', type=int, nargs='+', default=[12,15])
    ap.add_argument('--record', action='store_true')
    ap.add_argument('--cert', action='store_true')
    ap.add_argument('--local', action='store_true')
    args = ap.parse_args()
    pr['verify_constants']()
    target = 'u3r2_local.jsonl' if args.local else 'u3r2_complete.jsonl' if args.cert else 'u3r2_ap.jsonl'
    if args.cert and args.local:
        target = 'u3r2_holdout.jsonl'
    out = open(target,'x',encoding='ascii') if args.record else None
    try:
        for k in args.powers:
            row = json.dumps(run(k,args.cert,args.local))
            if out:
                print(row,file=out,flush=True)
            print(row,flush=True)
    finally:
        if out:
            out.close()
