"""Counts for the all-divisor test, using unweighted integer factorizations."""
import csv
import math
from pathlib import Path
import numpy as np
from jlgb_colour import log_bounds
from jlgb_search import primes


def palette(n):
    u,v=log_bounds(n)
    k=math.ceil(math.sqrt(n)/math.log(n))
    assert (k-1)**2*v**2<n<=k*k*u**2
    return k


def tau_count(n, isprime):
    total=0
    for p in range(2,n-1):
        if isprime[p]:
            m=n-p
            total+=sum(m%r==0 for r in range(2,math.isqrt(m-1)+1))
    return total


def counts(n, isprime):
    x=math.isqrt(n)
    u=math.isqrt(x)
    k=palette(n)
    assert u<=k
    L=math.log(n)
    v=np.frombuffer(isprime,dtype=np.uint8,count=n+1)
    pp=int(np.count_nonzero(v & v[::-1]))
    assert x<65535
    large=np.zeros(n//2+1,dtype=np.uint16)
    colours=np.full(x+1,-1,dtype=np.int32)
    inj=colours.copy()
    edge_count=0
    small=0
    star=np.zeros(n//2+1,dtype=bool)
    block=10*L
    left=math.ceil(n/(5*block))
    right=math.floor(n/(4*block))
    # For each s <= sqrt(n), colour the edges entirely in the small part.
    for s in range(2,x+1):
        a=v[n-2*s:n-s*s:-s].astype(bool)
        assert len(a)==s-2
        small+=int(a.sum())
        taken=set(colours[2:s][a].tolist())
        c=0
        while c in taken:
            c+=1
        colours[s]=c
        used=set(inj[2:s][a].tolist())
        c=s-2 if s<=u else 0
        while c in used:
            c+=1
        inj[s]=c
        assert s>u or c==s-2
    # Iterate each distinct factor pair r<s once. Count all neighbours s>x.
    for r in range(2,x+1):
        stop=(n-2)//r
        if stop<=r:
            continue
        hits=v[n-r*(r+1):1:-r]
        assert len(hits)==stop-r
        edge_count+=int(hits.sum())
        if stop>x:
            large[x+1:stop+1]+=hits[x-r:]
        if r==u:
            freq=np.bincount(large)
            assert len(freq)<=u
            e_star=int(large.sum())
            cost=-math.fsum(int(cnt)*math.log1p(-d/k)
                            for d,cnt in enumerate(freq))
            if n<=65536:
                alt=[sum(isprime[n-i*s] for i in range(2,min(u,(n-2)//s)+1))
                     for s in range(x+1,n//2+1)]
                assert sum(alt)==e_star and max(alt)==len(freq)-1
                assert math.isclose(cost,-math.fsum(math.log1p(-d/k) for d in alt))
        if block<=r<=2*block and isprime[r] and n%r:
            lo=max(x+1,left)
            hi=min(right,stop)
            if lo<=hi:
                star[lo:hi+1]|=hits[lo-r-1:hi-r].astype(bool)
    assert small+int(large.sum())==edge_count
    forest=int(np.count_nonzero(large))
    assert forest>=int(star.sum())
    if n<=65536:
        assert tau_count(n,isprime)==edge_count
    # If the small graph used < k colours, one unused colour suffices for
    # all large vertices, since two large vertices never form an edge.
    num_used=int(colours.max())+1
    num_inj=int(inj.max())+1
    mu=edge_count/k
    return [n,k,pp,edge_count,small,forest,int(star.sum()),num_used,
            int(num_used<k),round(mu,5),round(mu*(1-1/k),5),
            round(-forest*math.log1p(-1/k),5),round(mu/L**0.25,5),
            u,e_star,round(cost,5),round(mu/2,5),round(cost/mu,7),
            num_inj,int(num_inj<k)]


def distribution(n,isprime):
    # An independent simulation tests the moment identities for the random
    # part alone. It cannot estimate exponentially small probabilities.
    rng=np.random.default_rng(73731)
    k=palette(n)
    edges=[(r,s) for r in range(2,math.isqrt(n)+1)
           for s in range(r+1,(n-2)//r+1) if isprime[n-r*s]]
    a,b=np.array(edges).T
    trials=[]
    for _ in range(128):
        c=rng.integers(0,k,(128,n//2+1),dtype=np.int16)
        trials.extend(np.count_nonzero(c[:,a]==c[:,b],axis=1))
    print('MC',n,len(trials),'mean,variance',float(np.mean(trials)),float(np.var(trials)),
          'exact',len(edges)/k,len(edges)*(k-1)/(k*k))


if __name__=='__main__':
    ns=[8552,27908,32768,65536,10**6,2**20,2**22,9699690,
        2**24,20420400,32248292,2**26]
    p=primes(max(ns))
    with Path(__file__).with_name('jlgb_factor_tail.csv').open('w',newline='',encoding='utf-8') as f:
        writer=csv.writer(f)
        writer.writerow(['N','K','ordered_PP','E','small_edges','distinct_large_s',
                         'restricted_star_s','small_colours','proper_colouring_found',
                         'mu','variance','proved_exponent','T_exponent',
                         'U','E_star','B_N','half_mu','B_over_mu',
                         'inj_small_colours','inj_proper_found'])
        for n in ns:
            row=counts(n,p)
            print(row,flush=True)
            writer.writerow(row)
    distribution(ns[0],p)
