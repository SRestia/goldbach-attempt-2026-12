"""Explore fixed-centre nonnegative weights using exact divisor features."""
import math
import collections
import time
import sys
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix


def primes(N):
    isp = bytearray(b'\1')*(N+1)
    isp[0:2] = bytes(2)
    for p in range(2, math.isqrt(N)+1):
        if isp[p]:
            isp[p*p::p] = bytes(1+(N-p*p)//p)
    return isp


def inputs(N,D,full=False,mid=False):
    isp=primes(N)
    divs=[[] for _ in range(N+1)]
    for d in range(2,D+1):
        for i in range(d,N+1,d):
            divs[i].append(d)
    pp=[]
    b=collections.Counter()
    pc=collections.defaultdict(list)
    cc=collections.defaultdict(list)
    for x in range(N//3 if mid else 1, N//2+1):
        y=N-x
        if x==y:
            if isp[x]:
                raise ValueError("Choose N/2 composite for this experiment")
            continue
        if isp[x] and isp[y]:
            pp.append(x)
            b.update(divs[x]+divs[y])
        elif isp[x] or isp[y]:
            p=x if isp[x] else y
            if p>D:
                pc[tuple(divs[N-p])].append(x)
        elif x>1 and y>1:
            u,v=divs[x],divs[y]
            if u and v and u[0]*v[0]<=D and not full:
                continue
            terms=sorted(u+v)
            if full:
                cap=D*D if full=='all' else D if full is True else int(full)
                terms+=sorted(min(i,j)*(D+1)+max(i,j) for i in u for j in v if i*j<=cap)
            cc[tuple(terms)].append(x)
    return pp,b,pc,cc


def matrix(group,b):
    ids={k:i for i,k in enumerate(sorted({k for key in group for k in key}|set(b)))}
    idx=[]
    ptr=[0]
    for key in group:
        idx.extend(ids[k] for k in key)
        ptr.append(len(idx))
    A=csc_matrix((np.ones(len(idx)),idx,ptr),shape=(len(ids),len(group)))
    A.sum_duplicates()
    return A,np.array([float(b.get(k,0)) for k in ids])


def capacities(group,b,sign,U=2):
    A,bv=matrix(group,b)
    limits=np.array([len(group[k]) for k in group])
    res=linprog(-sign*np.ones(len(group)),A_eq=A,b_eq=bv,
                bounds=np.column_stack((-limits,(U-1)*limits)),method='highs')
    return (A.shape,round(-res.fun,6) if res.success else res.message)


def scan(N,D,full=False,mid=False):
    start=time.time()
    pp,b,pc,cc=inputs(N,D,full,mid)
    print(N,D,len(pp),sum(b.values()),'pc',capacities(pc,b,1),'cc',capacities(cc,{},-1),
          't',round(time.time()-start,2),flush=True)


if __name__=='__main__':
    for val in sys.argv[1:]:
        N=int(val)
        scan(N,math.isqrt(N))
