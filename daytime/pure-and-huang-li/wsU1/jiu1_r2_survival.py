"""Test the one-step probability relation after deleting every prime pair."""
import json
import math
import random
from collections import Counter
from fractions import Fraction as F
import numpy as np
from jiu1_r2_check import factor_tables


def masks(N,separate=False):
    # For these finite inputs min(N,log(N)**20)=N.
    assert math.log(N)**20>N
    prime, omega=factor_tables(2*N)
    qs=np.flatnonzero(prime & (np.arange(2*N+1)>N))
    f=[[] for _ in range(N+1)]
    squarefree=np.ones(N+1,dtype=bool)
    for p in np.flatnonzero(prime[:N]).tolist():
        squarefree[p*p::p*p]=False
        for n in range(p,N+1,p):
            f[n].append(p)
    signs={}
    def leg(p):
        if p not in signs:
            square=np.zeros(p,dtype=np.uint8)
            square[(np.arange(1,(p+1)//2,dtype=np.int64)**2)%p]=1
            signs[p]=square[qs%p]
        return signs[p]
    cols=[]
    other=[]
    full_ranks=[]
    cut=0
    ranks=Counter()
    for x in range(3,N//2+1,2):
        y=N-x
        if not squarefree[x] or not squarefree[y]:
            continue
        rank=len(f[x])+len(f[y])-2
        if not rank:
            cut+=1
            continue
        ranks[rank]+=1
        left=np.ones(len(qs),np.uint8)
        right=np.ones(len(qs),np.uint8)
        for v,good in ((x,left),(y,right)):
            for p in f[v][1:]:
                good &= (leg(p)==leg(f[v][0]))
        if separate:
            full_ranks.append(rank)
            cols.append(left)
            other.append(right)
        else:
            cols.append(left&right)
    arr=np.array(cols,dtype=np.uint8).T
    pack=lambda a:[int.from_bytes(row,'little') for row in
                   np.packbits(a,axis=1,bitorder='little')]
    assert len(cols) and cut
    if separate:
        other=np.array(other,dtype=np.uint8).T
        return (pack(arr),pack(other),full_ranks,cut,
                (arr.sum(axis=0)*other.sum(axis=0)).tolist())
    return pack(arr),pack(arr.T),cut,ranks


def exact(N):
    vectors,cols,cut,ranks=masks(N)
    t=(N-1).bit_length()
    freq=Counter(vectors)
    cur=Counter({(1<<len(cols))-1:1})
    ans=[]
    for j in range(t+1):
        nxt=Counter()
        for u,val in cur.items():
            for v,k in freq.items():
                s=u&v
                if s:
                    nxt[s]+=val*k
        cur=nxt
        if j>=t-1:
            ans.append(F(sum(cur.values()),len(vectors)**(j+1)))
    p,h=ans
    if not p:
        return dict(N=N,removed=cut,zero=True)
    D=h/p-F(1,2)-p/8
    return dict(N=N,t=t,Q=len(vectors),removed=cut,ranks=dict(ranks),
                p_exact=str(p),next_exact=str(h),p=float(p),ratio=float(h/p),
                D_exact=str(D),D=float(D),threshold=math.log(N)**-3,
                passes=bool(D>math.log(N)**-3))


def simulation(N,samples=160000):
    vectors,cols,cut,ranks=masks(N)
    t=(N-1).bit_length()
    rng=random.Random(N*2026+9)
    n=len(vectors)
    allones=(1<<len(cols))-1
    cnt=Counter()
    for _ in range(samples):
        mask=allones
        for j in range(t-3):
            mask &= vectors[rng.randrange(n)]
            if not mask:
                break
        cnt[mask]+=1
    def exact_tail(mask):
        # Three or four future draws, by inclusion-exclusion.
        # For large survivor sets, first split by one additional draw.
        if mask.bit_count()>16:
            states=Counter({mask:1})
            ans=[]
            for j in range(4):
                nxt=Counter()
                for u,w in states.items():
                    for v in vectors:
                        if u&v:
                            nxt[u&v]+=w
                states=nxt
                if j>=2:
                    ans.append(sum(states.values())/n**(j+1))
            return ans
        terms=[((1<<n)-1,-1)]
        while mask:
            bit=mask&-mask
            v=cols[bit.bit_length()-1]
            mask-=bit
            terms += [(u&v,-a) for u,a in terms if u&v]
        s3=s4=0
        for u,a in terms[1:]:
            b=u.bit_count()
            s3+=a*b**3
            s4+=a*b**4
        return s3/n**3,s4/n**4
    vals=[(*exact_tail(mask),freq) for mask,freq in cnt.items()]
    p=math.fsum(a*f for a,b,f in vals)/samples
    h=math.fsum(b*f for a,b,f in vals)/samples
    D=h/p-0.5-p/8
    se=math.sqrt(math.fsum(f*((b-h)/p-(h/p**2+0.125)*(a-p))**2
               for a,b,f in vals)/(samples*(samples-1)))
    return dict(N=N,t=t,Q=n,removed=cut,ranks=dict(ranks),samples=samples,
                p=p,ratio=h/p,D=D,D_se_delta_method=se,
                threshold=math.log(N)**-3,passes=D>math.log(N)**-3)


if __name__=='__main__':
    data=[exact(n) for n in (60,72,90,100,120,150,180,210,240,300,420)]
    sims=[simulation(n) for n in (1000,3000,6006,10000,20000,30030)]
    print(json.dumps(dict(exact=data,simulation=sims),indent=2))
