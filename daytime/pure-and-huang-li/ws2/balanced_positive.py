"""Fixed-center partition construction and integer check, positive_reductions II.

Only the graph on primes <=sqrt(N) and the small-divisor conditions are
needed. Trial permutations use a fixed seed for reproducibility.
"""
import json
import argparse
import random
from math import isqrt, log
import numpy as np
from rough_positive import odd_primes
from color_positive import cubert


def conflict_graph(n):
    x = isqrt(n)
    z = isqrt(x)
    primes = odd_primes(2*(x//2+2))
    vertices = [2]+[r for r in range(3,x+1,2) if primes[r//2]]
    fa = np.array(vertices,dtype=np.int64)
    # use a bounded number of rows at a time
    mat = np.empty((len(fa),len(fa)),bool)
    for i in range(0,len(fa),128):
        a = n-fa[i:i+128,None]*fa[None,:]
        ok = a>=2
        for p in vertices:
            if p>z:
                break
            ok &= (a==p)|(a%p!=0)
        mat[i:i+128] = ok
    np.fill_diagonal(mat,False)
    return vertices,mat


def layout(m,h):
    count=m//h
    extra=m-count*h
    assert extra<=count
    return [h+1]*extra+[h]*(count-extra)


def verify(n,vs,mat,groups,h):
    assert sorted(u for a in groups for u in a)==list(range(len(vs)))
    assert [len(a) for a in groups]==layout(len(vs),h)
    z=isqrt(isqrt(n))
    for a in groups:
        b=sorted(vs[u] for u in a)
        assert len(b)<3 or b[0]*b[1]*b[2]>n
        for i,r in enumerate(b):
            for s in b[i+1:]:
                m=n-r*s
                assert m>1
                assert any(m%d==0 and d<m for d in range(2,z+1))
        assert not mat[np.ix_(a,a)].any()


def construct(n,vs,mat,h,max_trials=64):
    seeds=[i for i,r in enumerate(vs) if r<=cubert(n)]
    sizes=layout(len(vs),h)
    if len(seeds)>len(sizes):
        return None
    rnd=random.Random(n)
    others=[i for i,r in enumerate(vs) if r>cubert(n)]
    for _ in range(max_trials):
        rng_near=others[:]
        rnd.shuffle(rng_near)
        todo=set(others)
        blocks=[]
        for i,r in enumerate(seeds):
            a=[r]
            for s in rng_near:
                # For the small, finite samples it suffices that each
                # filler exceed sqrt(N/r) for the current seed prime r.
                if s in todo and vs[r]*vs[s]**2>n and not any(mat[t,s] for t in a):
                    a.append(s)
                    todo.remove(s)
                    if len(a)==sizes[i]:
                        break
            if len(a)!=sizes[i]:
                break
            blocks.append(a)
        if len(blocks)!=len(seeds):
            continue
        v=sorted(todo)
        rnd.shuffle(v)
        rest=[]
        j=0
        for size in sizes[len(seeds):]:
            rest.append(v[j:j+size])
            j+=size
        bad=lambda a: sum(int(mat[r,s]) for i,r in enumerate(a) for s in a[i+1:])
        # Replace a bad edge by swapping one endpoint into another block.
        # The destination block must acquire no new conflicts.
        for i,a in enumerate(rest):
            while bad(a):
                u=next(t for t,r in enumerate(a) if any(mat[r,s] for s in a))
                order=list(range(len(rest)))
                rnd.shuffle(order)
                moved=False
                for j in order:
                    if j==i:
                        continue
                    b=rest[j]
                    for w in range(len(b)):
                        if any(mat[a[u],s] for k,s in enumerate(b) if k!=w):
                            continue
                        if any(mat[b[w],r] for k,r in enumerate(a) if k!=u):
                            continue
                        a[u],b[w]=b[w],a[u]
                        moved=True
                        break
                    if moved:
                        break
                if not moved:
                    break
            if bad(a):
                break
        if not any(bad(a) for a in rest):
            ans=blocks+rest
            verify(n,vs,mat,ans,h)
            return ans
    return None


def run(n):
    vs,mat=conflict_graph(n)
    m=len(vs)
    h=int(log(n)**0.5)
    result=dict(N=n,Z=isqrt(isqrt(n)),h=h,M=m,
                max_degree=int(mat.sum(1).max()),edges=int(mat.sum()//2))
    groups=construct(n,vs,mat,h)
    result["verified"]=groups is not None
    if groups:
        result["block_products"]=sum(len(g)*(len(g)-1)//2 for g in groups)
        result["groups"]=[[vs[i] for i in a] for a in groups]
    return result


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("centers",nargs="*",type=int,default=[1<<j for j in (20,24,26,27,28,29)]+[537000600])
    print(json.dumps([run(n) for n in ap.parse_args().centers],separators=(",",":")))
