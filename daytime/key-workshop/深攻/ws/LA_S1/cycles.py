"""Enumerate all labelled partitions, check every short subset marginal."""
from collections import defaultdict
from math import factorial,prod

def blocks(n):
    if n==0:
        yield ()
    else:
        b=n & -n
        sub=n
        while sub:
            if sub&b:
                for v in blocks(n^sub):
                    yield (sub,)+v
            sub=(sub-1)&n

for sizes in ((1,3,7,8),(8,9,10,11,12,13)):
    # All lengths in units 1/(100 * sum(sizes)).
    chips=[v*x for x in sizes[1:] for v in (48,52)]
    n=len(chips)
    lim=50*sum(sizes)
    lengths=[sum(x for i,x in enumerate(chips) if (s>>i)&1) for s in range(1<<n)]
    D=defaultdict(int)
    pos=neg=num=0
    free=n
    for P in blocks((1<<n)-1):
        num+=1
        sign=(-1)**(1+len(P))
        a=prod(factorial(s.bit_count()-1) for s in P)
        if sign>0:pos+=a
        else:neg+=a
        subs=[((),0)]
        for s in P:
            subs += [(b+(s,),u+s) for b,u in subs if lengths[u+s]<=lim]
        for b,u in subs:
            D[b]+=sign*a
            free=min(free,n-u.bit_count())
    print(sizes,num,pos,neg,'tests',len(D),'max error',max(map(abs,D.values())),'min free',free)
    assert pos==neg==factorial(n)//2 and not any(D.values()) and free>=2
