"""Counts of Jacobi-positive nonsquares and their additive modular images.

Only positive defects are used to mark spurious hits. The array at index j
represents n = 2*j+1. Set the gap to -1 for 1 and nontrivial powers.
"""
from __future__ import annotations
from math import isqrt, log
import json
import argparse
import numpy as np
from rough_positive import odd_primes


def gaps(limit):
    assert limit%2==0 and 10<=limit<2**30
    prime=odd_primes(limit)
    phi=np.arange(1,limit,2,dtype=np.int32)
    rem=phi.copy()
    om=np.zeros(len(phi),dtype=np.uint8)
    for p in range(3,isqrt(limit)+1,2):
        if not prime[p//2]:
            continue
        div=phi[p//2::p]
        div-=div//p
        om[p//2::p]+=1
        pk=p
        while pk<limit:
            rem[pk//2::pk]//=p
            pk*=p
    mask=np.flatnonzero(rem>1)
    phi[mask]-=phi[mask]//rem[mask]
    om[mask]+=1
    del mask, rem
    a=(phi>>1)-(phi>>om)
    del phi
    for b in range(3,isqrt(limit)+1,2):
        v=b*b
        while v<limit:
            a[v//2]=-1
            v*=b
    assert a[0]==-1 and np.array_equal((a==0),prime)
    return a


def witnessed_moduli(census,Q):
    # census[d] is the multiplicity of the positive sum d, with census[0]=0.
    out=np.zeros(Q,dtype=np.int64)
    for k in range(1,(len(census)-1)//Q+1):
        v=census[k*Q:2*k*Q:k]
        out[:len(v)]+=v
    return out


def harmonic_counts(values,cut):
    return np.bincount(values,minlength=cut)


def analyze(n,gap,scales=(1,4,16)):
    assert n%2==0 and n//2<=len(gap)
    k=(n//2+1)//2
    x=gap[:k]
    y=gap[n//2-1:n//2-1-k:-1]
    elig=(x>=0)&(y>=0)
    D=x+y
    pp=int(np.count_nonzero(elig&(D==0)))
    valid=elig&(D>0)
    pos=harmonic_counts(D[valid],n//2+1)
    pure=harmonic_counts(D[(x>0)&(y>0)],n//2+1)
    gg=gap[:n//2]
    one=harmonic_counts(gg[gg>0],n//2+1)
    singles=int(np.count_nonzero(one))
    total=int(np.count_nonzero(pos))
    rows=[]
    for scale in scales:
        Q=int(n/(scale*log(n)**.75))
        assert Q>=3
        hits=witnessed_moduli(pos,Q)
        both=witnessed_moduli(pure,Q)
        unary=witnessed_moduli(one,Q)
        broadened=((hits>0)|(unary>0))
        data=dict(scale=scale,Q=Q,moduli=Q,positive_hits=int(np.count_nonzero(hits)),
                  nonprime_rate=float(np.mean(hits>0)),
                  two_composite_moduli=int(np.count_nonzero(both)),
                  augmented_moduli=int(np.count_nonzero(broadened)),
                  augmented_rate=float(np.mean(broadened)),
                  positive_representations=int(hits.sum()),two_composite_representations=int(both.sum()))
        if np.any(both):
            q=int(np.flatnonzero(both)[0])+Q
            i=int(np.flatnonzero((x>0)&(y>0)&(D%q==0))[0])
            data['nonprime_example']=dict(q=q,x=2*i+1,y=n-2*i-1,
                                            a=int(x[i]),b=int(y[i]),multiple=int(D[i]//q))
        rows.append(data)
    return dict(N=n,criterion=float(log(n)**(-.125)),
                unordered_prime_pairs=pp,
                positive_distinct=total,positive_support_size=int(valid.sum()),
                single_distinct=singles,table=rows)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('centers',type=int,nargs='*',default=[
        65536,262144,1048576,4194300,4194302,4194304,16777216,20000000,20000002,33554432])
    args=ap.parse_args()
    a=gaps(max(args.centers))
    print(json.dumps([analyze(n,a) for n in args.centers],indent=2))

