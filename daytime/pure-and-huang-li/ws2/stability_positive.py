"""Fixed-N stability test for the two Jacobi gaps.

The sampled event discards the entire double-zero stratum. A trial records
the first new prime at which no tested representation survives, separating
one distinct nonzero label from two distinct nonzero labels.
"""
from __future__ import annotations
from math import log, log2, isqrt, ceil, exp, floor
from random import Random
from collections import Counter
import argparse
import json
import numpy as np
from rough_positive import odd_primes
from jacobi_positive import gaps


def kernel_table(limit):
    """Squarefree part, leaving label 0 unchanged."""
    d=np.arange(limit+1,dtype=np.int32)
    primes=odd_primes(2*(isqrt(limit)//2+2))
    for p in range(2,isqrt(limit)+1):
        if p!=2 and not (p%2 and primes[p//2]):
            continue
        pp=p*p
        h=pp
        while h<=limit:
            d[h::h]//=pp
            h*=pp
    return d


def strata(n,gap,kernel):
    k=(n//2+1)//2
    x=gap[:k]
    y=gap[n//2-1:n//2-1-k:-1]
    good=(x>=0)&(y>=0)
    a,b=kernel[x[good]],kernel[y[good]]
    lo,hi=np.minimum(a,b),np.maximum(a,b)
    real=int(np.count_nonzero(hi==0))
    single=np.unique(hi[(hi>0)&((lo==0)|(lo==hi))])
    mask=(lo>0)&(lo!=hi)
    return real,single,lo[mask],hi[mask]


def local(ell,ls,ds1,ds2):
    # Argument zero of the sign character is never permitted for d>0.
    # The original a=0 is always permitted and is handled by strata().
    if ls.size+ds1.size*2<1200:
        expn=(ell-1)//2
        def passed(values):
            return np.fromiter((pow(-d,expn,ell)==1 for d in values.tolist()),
                               count=values.size,dtype=bool)
    else:
        j=np.arange(1,ell//2+1,dtype=np.int64)
        accept=np.zeros(ell,dtype=bool)
        accept[-(j*j)%ell]=True
        def passed(values):
            return accept[values%ell]
    s=ls[passed(ls)]
    both=passed(ds1)&passed(ds2)
    return s,ds1[both],ds2[both]


def trial(rng,primes,s,a,b,fixed=None):
    ds=dd=step=0
    history=[]
    while len(s) or len(a):
        ell=rng.choice(primes) if fixed is None else fixed[step]
        step+=1
        s,a,b=local(ell,s,a,b)
        if len(s):
            ds=step
        if len(a):
            dd=step
        history.append((ell,len(s),len(a)))
    return ds,dd,history


def run(n,gap,kernel,num,seed):
    real,S,A,B=strata(n,gap,kernel)
    H=log(n)
    L=log(H)
    Y=ceil(H**5)
    auxprime=odd_primes(2*Y+2)
    pr=[2*i+1 for i in np.flatnonzero(auxprime).tolist() if Y<=2*i+1<=2*Y]
    rng=Random(seed+n)
    hist=Counter()
    first=[]
    for j in range(num):
        ds,dd,h=trial(rng,pr,S,A,B)
        hist[(ds,dd)]+=1
        if j<3:
            first.append(h)
    def count_at(t):
        sure=sum(v for (a,b),v in hist.items() if a>=t)
        dbl=sum(v for (a,b),v in hist.items() if b>=t)
        allc=sum(v for (a,b),v in hist.items() if max(a,b)>=t)
        return dict(t=t,one=sure,two=dbl,total=allc,
                    empirical_success=allc/num,one_prediction=1-exp(-len(S)/2**t),
                    drop=sum(v for (a,b),v in hist.items() if max(a,b)==t)/num)
    t0=max(0,floor(log2(n)-2*L**2))
    t1=ceil(log2(n))+2
    table=[count_at(t) for t in range(t0,t1+1)]
    peak=max(table,key=lambda v:v['drop'])
    return dict(N=n,ordered_before_symmetry=n//2,unordered_double_zero=real,
                one_label_count=len(S),two_label_rows=len(A),log2M=log2(len(S)),
                trial_count=num,seed=seed+n,Y=Y,auxiliary_primes=len(pr),
                t0=t0,t1=t1,early=count_at(t0),peak_entire_table=peak,
                histogram=sorted(hist.items()),first=first,table=table)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('centers',type=int,nargs='*',default=[
        16384,65536,262144,1048576,4194300,4194302,4194304])
    ap.add_argument('--trials',type=int,default=1024)
    ap.add_argument('--seed',type=int,default=81261)
    args=ap.parse_args()
    G=gaps(max(args.centers))
    D=kernel_table(int(G.max()))
    print(json.dumps([run(n,G,D,args.trials,args.seed) for n in args.centers],
                     separators=(',',':')))

