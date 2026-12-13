"""Sample the small quadratic-residue test from residue_lower.md.

The printed false-hit counts deliberately omit all two-prime representations.
All counted products are odd, squarefree, and contain at least two primes.
"""
import argparse
from collections import Counter
import json
from math import isqrt, log, log2, ceil, exp
from random import Random
from statistics import mean
from time import perf_counter

import numpy as np
from rough_positive import odd_primes


def prepare(n):
    assert n%2 == 0
    P = log(n)
    low = ceil(P**5)
    t = int(log2(n/P**1.5))
    assert 1<=t<29
    upper = max(n,2*low+2)
    prime = odd_primes(upper)
    qs = np.flatnonzero(prime).astype(np.int32)*2+1
    aux = qs[(qs>=low)&(qs<=2*low)].tolist()
    qs = qs[qs<n]
    p = prime[:n//2]
    sf = np.ones(n//2,dtype=bool)
    spf = np.zeros(n//2,dtype=np.int32)
    for r in reversed(qs[qs<=isqrt(n)].tolist()):
        spf[r*r//2::r] = r
        sf[r*r//2::(r*r)] = False
    # 1 has no factor and is not admitted.
    sf[0] = False
    cand = np.flatnonzero(sf & ~p).astype(np.int32)*2+1
    u = spf[cand//2]
    assert u.min()>=3
    v = cand//u
    v = np.where(p[v//2],v,spf[v//2])
    assert np.all(u<v)
    a = np.searchsorted(qs,u).astype(np.int32)
    b = np.searchsorted(qs,v).astype(np.int32)
    return low,t,aux,qs,p,spf,cand,a,b


def colors(qs,characters):
    # Legendre symbol +1 is one bit. A zero symbol rules out a collision
    # between distinct prime divisors, so those vertices get private labels.
    code = np.zeros(len(qs),dtype=np.uint32)
    for ell in characters:
        half = np.arange(1,ell//2+1,dtype=np.int64)
        pos = np.zeros(ell,dtype=np.uint8)
        pos[half*half%ell] = 1
        code <<= 1
        code |= pos[qs%ell]
    for ell in set(characters):
        i = int(np.searchsorted(qs,ell))
        if i<len(qs) and qs[i]==ell:
            code[i] = (1<<31)+i
    return code


def run(n,trials,seed):
    low,t,aux,qs,p,spf,cand,a,b = prepare(n)
    rng=Random(seed+n)
    cutoff=isqrt(isqrt(n))
    weak=exp(log(n)**.25)
    counts=[]
    witnesses=[]
    for rep in range(trials):
        chars = [rng.choice(aux) for _ in range(t)]
        color = colors(qs,chars)
        maybe = np.flatnonzero(color[a]==color[b])
        accepted=set()
        for i in maybe:
            m=int(cand[i])
            u=m//(int(qs[a[i]])*int(qs[b[i]]))
            while u>1:
                r=int(spf[u//2]) or u
                if color[int(np.searchsorted(qs,r))]!=color[a[i]]:
                    break
                u//=r
            if u==1:
                accepted.add(m)
        direct=sum(bool(p[(n-m)//2]) for m in accepted)
        both=sum(m<=n-m and n-m in accepted and
                 (int(spf[m//2])>cutoff or int(spf[(n-m)//2])>cutoff)
                 for m in accepted)
        eligible=sum(n-m>1 and (bool(p[(n-m)//2]) or int(spf[(n-m)//2])>cutoff)
                     for m in accepted)
        near=sum(n<=3*m and 2*m<=n and n**.1<=int(spf[m//2])<=n**.2
                 and n%int(spf[m//2])!=0 and bool(p[(m//int(spf[m//2]))//2])
                 and weak<int(spf[(n-m)//2])<=cutoff for m in accepted)
        counts.append((len(accepted),direct,both,eligible,near))
        if rep<2:
            witnesses.append(dict(moduli=chars,accepted_composites=sorted(accepted)))
    full=sum(1 for a0,d,e,f,g in counts if d or e)
    return dict(N=n,low=low,t=t,trials=trials,seed=seed+n,
                auxiliary_primes=len(aux),composite_pool=len(cand),
                average_accepted=mean(c[0] for c in counts),
                empty=sum(c[0]==0 for c in counts),
                average_near=mean(c[4] for c in counts),
                nonempty_near=sum(c[4]>0 for c in counts),
                average_prime_partners=mean(c[1] for c in counts),
                composite_composite=sum(c[2] for c in counts),
                hit_trials_excluding_prime_pairs=full,
                relaxed_frequency=full/trials,threshold=log(n)**(-0.25),
                rough_partners_trials=sum(c[3]>0 for c in counts),
                histogram=sorted(Counter(counts).items()),witnesses=witnesses)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('centers',nargs='*',type=int,default=[
        262144,1048576,4194300,4194302,4194304,16777216])
    ap.add_argument('--trials',type=int,default=256)
    ap.add_argument('--seed',type=int,default=72604)
    args=ap.parse_args()
    print(json.dumps([run(n,args.trials,args.seed) for n in args.centers],separators=(',',':')))
