"""Two independent endpoint tests, with all genuine prime rows removed."""
import json
import math
import random
from collections import Counter
from fractions import Fraction
from jiu1_r2_survival import masks


def trial(N):
    L,R,ranks,removed,counts=masks(N,True)
    Q=len(L)
    res=[]
    for k in (2,4):
        t=((N-1).bit_length()+k-1)//k
        keep=sum(1<<i for i,a in enumerate(ranks) if a%k==0)
        exact_mean=Fraction(sum(n**t for a,n in zip(ranks,counts) if a%k==0),Q**(2*t))
        mean_all=Fraction(sum(n**t for n in counts),Q**(2*t))
        if N<=420:
            states=Counter({keep:1})
            for stream in (L,R):
                freq=Counter(stream)
                for _ in range(t):
                    nxt=Counter()
                    for s,w in states.items():
                        for mask,f in freq.items():
                            if mask&s:
                                nxt[s&mask]+=w*f
                    states=nxt
            prob=Fraction(sum(states.values()),Q**(2*t))
            assert prob<=exact_mean
            check=dict(exact=str(prob),p=float(prob))
        else:
            n=100000
            success=0
            nonempty=0
            rng=random.Random((N<<3)+k)
            for _ in range(n):
                mask=(1<<len(ranks))-1
                for _ in range(t):
                    mask &= L[rng.randrange(Q)]&R[rng.randrange(Q)]
                success+=int((keep&mask)!=0)
                nonempty+=int(bool(mask))
            check=dict(trials=n,successes=success,p=success/n,
                       any_parity_p=nonempty/n)
        res.append(dict(k=k,t=t,colors=2**t,rows=keep.bit_count(),
                        exact_mean_hits=str(exact_mean),union_upper=float(exact_mean),
                        mean_all=float(mean_all),threshold=1/math.log(N),**check))
    return dict(N=N,removed=removed,Q=Q,results=res)


if __name__=='__main__':
    ns=[60,72,90,100,120,150,180,210,240,300,420,1000,3000,6006,10000,20000,30030]
    print(json.dumps([trial(n) for n in ns],indent=2))

