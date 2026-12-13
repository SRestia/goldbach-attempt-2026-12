"""One new quadratic character, all sign strings integrated exactly.

Every row containing two primes is deliberately removed. With moduli fixed,
a surviving mixed pair determines one and only one sign string. Two composite
entries must give the same string. Counts are exact over all binary strings,
with a Monte Carlo average only over the auxiliary prime moduli.
"""
from math import ceil,isqrt,log,log2
from random import Random
from collections import Counter
from statistics import mean,stdev
import json
import argparse
import numpy as np
from rough_positive import odd_primes


def rows(n):
    assert 12<=n<2**30 and n%2==0
    prime=odd_primes(n)
    sf=np.ones(n//2,dtype=bool)
    sf[0]=False
    for p in range(3,isqrt(n)+1,2):
        if prime[p//2]:
            sf[p*p//2::p*p]=False
    comp=sf&~prime
    singles=np.flatnonzero(comp&prime[::-1]).astype(np.int32)*2+1
    half=n//2
    if half%2 and comp[half//2]:
        singles=np.append(singles,np.int32(half))
    left=np.flatnonzero((comp&comp[::-1])[:half//2]).astype(np.int32)*2+1
    return singles,left,n-left,int(np.count_nonzero(prime & prime[::-1]))


def lookup(ell):
    # 0 encodes Legendre -1, 1 encodes +1, 2 means excluded.
    tab=np.zeros(ell,dtype=np.uint8)
    r=np.arange(1,ell//2+1,dtype=np.int64)
    tab[r*r%ell]=1
    tab[0]=2
    return tab


def take_step(mod,S,A,B,s,e):
    tab=lookup(mod)
    c=tab[S%mod]
    keep=c<2
    s=((s<<1)|c)[keep]
    S=S[keep]
    low,high=tab[A%mod],tab[B%mod]
    alive=(low==high)&(low<2)
    e=((e<<1)|low)[alive]
    return S,A[alive],B[alive],s,e


def experiment(S,A,B,mods):
    s=np.zeros(len(S),dtype=np.uint32)
    e=np.zeros(len(A),dtype=np.uint32)
    counts=[]
    for step,mod in enumerate(mods,1):
        S,A,B,s,e=take_step(mod,S,A,B,s,e)
        if step>=len(mods)-1:
            key=np.concatenate((s,e))
            counts.append((int(np.unique(key).size),len(s),len(e)))
    return counts[0],counts[1]


def run(n,trials,seed):
    t=(n-1).bit_length()
    K=1<<t
    Y=ceil(log(n)**5)
    allp=odd_primes(2*Y+2)
    aux=[2*i+1 for i in np.flatnonzero(allp).tolist() if Y<=2*i+1<=2*Y]
    rng=Random(seed+n)
    S,A,B,R=rows(n)
    records=[]
    samples=[]
    for j in range(trials):
        mods=[rng.choice(aux) for _ in range(t+1)]
        first,second=experiment(S,A,B,mods)
        records.append((first,second))
        if j<2:
            samples.append(dict(moduli=mods,prefix=first,next=second))
    h1=mean(x[0] for x,y in records)
    h2=mean(y[0] for x,y in records)
    p1=h1/K
    p2=h2/(2*K)
    deltas=[y[0]-x[0] for x,y in records]
    return dict(N=n,t=t,K=K,Y=Y,auxiliary_count=len(aux),seed=seed+n,trials=trials,
                removed_ordered_R=R,one_label_rows=len(S),two_label_rows=len(A),
                mu=len(S)/K,p=p1,p_next=p2,ratio=p2/p1,
                bernoulli_coefficient=(p2-.5*p1)/p1**2,
                independence_model=(1-(1-1/K)**len(S)),
                average_added_patterns=mean(deltas),
                sd_added_patterns=stdev(deltas) if trials>1 else None,
                mean_doubles=mean(x[2] for x,y in records),
                hypothetical_bound=4*(p2-p1/2-p1*p1/4),
                histogram=sorted(Counter(records).items()),samples=samples)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('centers',nargs='*',type=int,default=[
        16384,65536,262144,1048576,1048578,4194300,4194304])
    ap.add_argument('--seed',type=int,default=249104)
    ap.add_argument('--trials',type=int,default=256)
    args=ap.parse_args()
    print(json.dumps([run(n,args.trials,args.seed) for n in args.centers],
                     separators=(',',':')))

