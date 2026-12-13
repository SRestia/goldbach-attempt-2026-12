"""Finite lower bound using Z_b of (34) and no asymptotic constants.

Run in wsU3 with D:/anaconda/python.exe -I -B u3r2_positive_cert.py.
The precomputed positive-distribution JSON is read only. If it is still
being generated, use --powers and specify just the completed exponents.
"""
import argparse
from fractions import Fraction
from math import ceil
import json
from runpy import run_path

import numpy as np
from numba import njit

pos = run_path('u3r2_positive.py')
ap = run_path('u3r2_ap.py')
pr,api = pos['pr'],pos['api']
K, R, Q = pos['K'],pos['R'],pr['Q']
SCALE, FINE = 1024, 2**14
assert 2*pos['SCALE']==SCALE


@njit(cache=False)
def coefficients(x,k,prime,mu,lo,hi,cut,top):
    # 2*512*log_2 units. Central region cut < b <= top.
    y = k*512
    a = np.zeros(x//2,np.int64)
    loss = np.zeros(x//4,np.int64)
    for b in range(1,cut+1,2):
        wl = max(0,y-2*hi[b])
        wh = y-2*lo[b]
        # Q_b - 2*1_{d=1}. The m=1 term is corrected at the end.
        a[b//2] -= wh
        for d in range(3,x//b+1,2):
            if mu[d]:
                a[b*d//2] += wl
        # If p=N-bd is prime and gcd(b,N)>1 then p|b.
        for p in range(3,b+1,2):
            if prime[p] and b%p==0:
                for d in range(3,(x-p)//b+1,2):
                    n = p+b*d
                    if n>x//2 and mu[d]==1:
                        loss[(n-x//2-2)//2] += 2*wh
    a[0] += y
    for d in range(1,x//(top+1)+1,2):
        if not mu[d]:
            continue
        for b in range((top+1)|1,x//d+1,2):
            if mu[d]>0:
                a[b*d//2] += 2*lo[b]-y
            else:
                a[b*d//2] -= 2*hi[b]-y
    return a,loss


def local_upper(x,k,prime,mu,cut,constants,evens):
    # The N-dependent factor A_1/pi(N), then the b-dependent factor.
    bb = pos['factors'](x,prime,*constants)[1]
    phi,_,hc,_,wh = pos['parameters'](cut,prime,k)
    a = np.zeros(cut+1,np.int64)
    for b in range(1,cut+1,2):
        a[b] = ceil(Fraction(FINE*int(wh[b])*int(hc[b]),R*int(phi[b])))
    # Eliminate b not coprime to N using exact inclusion-exclusion.
    w = np.zeros(x//2+1,np.int64)
    for d in range(1,cut+1,2):
        if mu[d]:
            w[::d] += int(mu[d])*int(a[d::d].sum())
    w = w[x//4+1:]
    assert np.all(w>=0)
    assert int(w.max())*int(bb.max())+K < 2**63
    c = (w*bb+K-1)//K
    assert int(c.max())*x+FINE < 2**63
    return (c*np.cumsum(prime,dtype=np.int64)[evens]+FINE-1)//FINE


def run(row,constants):
    x,cut = row['X'],row['B']
    k = x.bit_length()-1
    assert 12<=k<=23 and x==1<<k
    prime,mu = api['sieve'](x)
    evens = np.arange(x//2+2,x+1,2,dtype=np.int64)
    lo,hi = api['log_bounds'](x)
    top = api['exact_b'](x)
    center,loss = coefficients(x,k,prime,mu,lo,hi,cut,top)
    charge = ap['charge_kernel'](x,prime,mu,lo,hi,k,cut+1,top)
    center -= charge
    core = api['main_lower'](prime,center)[x//4:].copy()
    basic = local_upper(x,k,prime,mu,cut,constants,evens)
    net = core-loss-basic
    # Upper bound for 1024*T_delta/log(2) from the simultaneous maximum.
    # IEEE binary64 rounding padded well beyond one ulp.
    cost_permille = ceil(1000*(row['max_upper']+1e-8))
    shi = pr['prep'](x,prime,4)[2]
    den = k*480*(Q//SCALE)
    assert int(shi.max())*x*cost_permille+den < 2**63
    global_cost = (shi*evens*cost_permille+den-1)//den
    coarse_nonpositive = int((net<=global_cost).sum())
    if k<=17:
        # Small blocks are sensitive to using the worst cost of the
        # whole block. Recompute the individual integer penalties.
        aa,bb = pos['factors'](x,prime,*constants)
        pars = pos['parameters'](cut,prime,k)
        high = pos['calc'](x,prime[1::2].copy(),mu,np.cumsum(prime,dtype=np.int64)[evens],
                           aa,bb,*pars,4096)[1]
        cost = (high+pos['U']-1)//pos['U']
    else:
        cost = global_cost
    diff = net-cost
    norm = k*SCALE
    lower = -((-diff)//norm)
    for j in np.unique(np.r_[0,np.argmin(diff),np.argmax(diff),x//4-1]):
        n = int(evens[j])
        assert int(core[j])==int(prime[1:n:2].astype(np.int64)@center[n//2-1::-1])
        truth = int(prime[1:n:2].astype(np.int64)@prime[n-1:0:-2])
        assert int(lower[j])<=truth
    worst = int(np.argmin(diff))
    return dict(X=x,centers=x//4,V=cut,U=top,T_upper_permille=cost_permille,
                coarse_nonpositive=coarse_nonpositive,individual_cost=(k<=17),
                min_net=int(net.min()),nonpositive=int((diff<=0).sum()),
                N_min=int(evens[worst]),min_R=int(lower[worst]),
                min_gap=int(diff[worst]),norm=norm,worst_core=int(core[worst]),
                worst_loss=int(loss[worst]),worst_basic=int(basic[worst]),
                worst_cost=int(cost[worst]))


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--powers',type=int,nargs='+',default=list(range(12,24)))
    parser.add_argument('--record',action='store_true')
    args = parser.parse_args()
    pr['verify_constants']()
    constants = pos['initial']()
    with open('u3r2_positive.jsonl',encoding='ascii') as f:
        data = {r['X'].bit_length()-1:r for r in map(json.loads,f)}
    assert all(i in data for i in args.powers)
    out = open('u3r2_positive_cert.jsonl','x',encoding='ascii') if args.record else None
    try:
        for n in args.powers:
            line = json.dumps(run(data[n],constants))
            print(line,flush=True)
            if out:
                print(line,file=out,flush=True)
    finally:
        if out:
            out.close()
