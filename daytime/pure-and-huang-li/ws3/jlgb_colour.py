"""Finite checks for the conditional colouring argument, using integer sieves.

Columns cost and threshold are printed decimals. The column certified uses
rational upper bounds for logs and integer comparisons for the powers.
"""
import csv
import heapq
import math
from fractions import Fraction
from pathlib import Path

from jlgb_search import primes
from jlgb_rough import cube_root


def log_bounds(n):
    # log(n) = b log(2) + log(n/2^b). The atanh arguments are at most 1/3.
    def segment(y):
        s = sum(2*y**(2*j+1)/(2*j+1) for j in range(20))
        return s, s + 2*y**41/(41*(1-y*y))
    b = n.bit_length()-1
    a, c = segment(Fraction(1,3))
    h, j = segment(Fraction(n-2**b, n+2**b))
    return b*a+h, b*c+j


def palette(n):
    u,v=log_bounds(n)
    k=math.ceil(16*math.sqrt(n)/math.log(n)**2.5)
    assert (k-1)**2 * v**5 < 256*n <= k*k*u**5
    return k


def reverse_order(g):
    deg=[len(row) for row in g]
    heap=[(z,i) for i,z in enumerate(deg)]
    heapq.heapify(heap)
    order=[]
    while heap:
        d,i=heapq.heappop(heap)
        if d!=deg[i]:
            continue
        order.append((i,d))
        deg[i]=-1
        for j in g[i]:
            if deg[j]>=0:
                deg[j]-=1
                heapq.heappush(heap,(deg[j],j))
    return order[::-1]


def test(N,P):
    x=math.isqrt(N)
    V=[p for p in range(cube_root(N)+1,x+1) if P[p]]
    K=palette(N)
    G=[set() for p in V]
    for i,r in enumerate(V):
        for j in range(i):
            if P[N-r*V[j]]:
                G[i].add(j)
                G[j].add(i)
    order=reverse_order(G)
    dmax=max(d for i,d in order)
    col=[-1]*len(V)
    for i,d in order:
        used=[col[j] for j in G[i] if col[j]>=0]
        assert len(used)==d
        col[i]=next(k for k in range(K) if k not in used)
    # Count collisions by a separate pass over all candidate factorizations.
    extra=hit=0
    for i,r in enumerate(V):
        for j in range(i):
            if col[i]==col[j]:
                extra+=1
                hit+=P[N-r*V[j]]
    assert hit==0
    a,b=divmod(len(V),K)
    guaranteed=K*a*(a-1)//2+a*b
    assert extra>=guaranteed
    # Include the probability of an injection on the independently coloured left.
    # Use -log(1-y) <= y + y^2/(2*(1-y)) and a rational log(N) bound.
    left_cost=sum(-math.log1p(-i/x) for i in range(len(V)))
    if dmax<K:
        cost=left_cost+sum(-math.log1p(-d/K) for _,d in order)
        upper=sum(Fraction(d,K)+Fraction(d*d,2*K*(K-d)) for _,d in order)
        upper+=sum(Fraction(i,x)+Fraction(i*i,2*x*(x-i)) for i in range(len(V)))
        cert=int(upper**4 * log_bounds(N)[1]**3 < N**2)
    else:
        cost=None
        cert=0
    # Direct ordered counts. A signed shadow subtracts one unit at each of
    # R composite complements with at least two distinct prime factors.
    import numpy as np
    view=np.frombuffer(P,dtype=np.uint8,count=N+1)
    R=int(np.count_nonzero(view & view[::-1]))
    powers=set()
    for r in range(2,x+1):
        if P[r]:
            w=r*r
            while w<N:
                powers.add(w)
                w*=r
    pc=np.flatnonzero(view[2:N-1] & (1-view[N-2:1:-1]))+2
    # Take the first R prime indices, allowing p>N/2 if the left half
    # alone cannot supply R distinct composite complements.
    pc=pc[:R+len(powers)]
    anchors=N-pc
    anchors=anchors[~np.isin(anchors,np.array(list(powers)))][:R]
    assert len(anchors)==R and np.all(anchors[1:]<anchors[:-1])
    assert int(view[N-anchors].sum())==R+hit
    below=int(np.count_nonzero(2*anchors<=N))
    # Zeroing each larger prime endpoint (the midpoint for a diagonal pair)
    # cannot create a new edge. Verify that it removes every prime pair.
    left=np.flatnonzero(view[:N//2+1] & view[N:N-N//2-1:-1])
    removed={N-int(r) for r in left}
    assert 2*len(removed)-int(N//2 in removed)==R
    nqr=all(pow(N,r//2,r)==r-1 for r in range(3,74,2) if P[r])
    return [N,len(V),x,K,sum(map(len,G))//2,dmax,max(col)+1,guaranteed,extra,
            R,hit,round(left_cost,5),'' if cost is None else round(cost,5),
            round(math.sqrt(N)/math.log(N)**0.75,5),cert,below,int(nqr)]


if __name__=='__main__':
    centres=[8552,27908,32768,65536,10**6,2**20,2**22,2**24,2**26,
             32248292,21891812,30356618,16828052,
             29333304,20420400,9699690,19399380,38798760,58198140,63063000,51051000]
    isp=primes(max(centres))
    out=Path(__file__).with_name('jlgb_colour.csv')
    with out.open('w',encoding='utf-8',newline='') as fp:
        wr=csv.writer(fp)
        wr.writerow(['N','vertices','K_left','K_right','edges','max_backdegree','used','min_extras',
                     'actual_extras','ordered_PP','fake_hits','left_cost','cost','threshold','certified',
                     'signed_anchors_at_or_below_half','all_odd_primes_to_73_nonresidues'])
        for n in centres:
            row=test(n,isp)
            print(row,flush=True)
            wr.writerow(row)
