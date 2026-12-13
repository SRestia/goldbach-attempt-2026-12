"""Verification of section 6 constants and tests of prime-free candidate lists.

Each tested row is N=p+uv with distinct odd primes u,v. The actual prime
pairs are never allowed into either list. The Monte Carlo results are not
maxima over lists. Run from the workspace with python -B.
"""
import json
import math
from fractions import Fraction as F
import numpy as np
from jiu1_r2_check import log_bounds, factor_tables


def certify():
    alpha=F(249,500)
    a=alpha/5
    b=F(1,3)
    m=4096
    dx=(b-a)/m
    scale=10**14
    c=0
    for j in range(m):
        x=a+j*dx
        c+=math.ceil(scale*log_bounds(2-3*x)[1]/(x*(1-x)))
    c=F(c,scale)*dx
    value=(2*log_bounds(F(4),40)[0]-log_bounds(4*b/(alpha-b),80)[1]
           -F(5,48)-c)/alpha
    assert value>F(16,100)
    return dict(C_upper=str(c),coefficient_lower_decimal=float(value),
                lower_above_016=True)


def get_edges(N,prime):
    ps=np.flatnonzero(prime[:N])
    edges=[]
    for u in ps[1:].tolist():
        if u*u>=N:
            break
        vs=ps[(ps>u)&(ps<=(N-3)//u)]
        for v in vs[prime[N-u*vs]].tolist():
            edges.append((u,v))
    return edges


def forest_list(edges,K):
    parent={}
    def find(i):
        while i!=parent.setdefault(i,i):
            i=parent[i]
        return i
    out=[]
    for p,q in edges:
        u,v=find(p),find(q)
        if u==v:
            continue
        parent[max(u,v)]=min(u,v)
        out.append((p,q))
        if len(out)==K:
            break
    return out


def dense_list(edges,K):
    # Deterministic greedy list favoring short cycles. It need not be optimal.
    pool=edges[:min(len(edges),20000)]
    connected={}
    out=[]
    triangles=0
    for _ in range(K):
        def key(edge):
            p,q=edge
            a,b=connected.get(p,set()),connected.get(q,set())
            return len(a&b),int(bool(a))+int(bool(b)),-max(p,q),-min(p,q)
        if not pool:
            break
        best=max(pool,key=key)
        triangles+=key(best)[0]
        u,v=best
        out.append(best)
        connected.setdefault(u,set()).add(v)
        connected.setdefault(v,set()).add(u)
        pool.remove(best)
    return out,triangles


def exact_fraction(signs,rows,t):
    a,b=rows
    k=len(a)
    if k>20:
        return None
    same=signs[a]==signs[b]
    masks=(same*(1<<np.arange(k))[:,None]).sum(axis=0)
    counts=np.bincount(masks,minlength=2**k)
    for i in range(k):
        pairs=counts.reshape(-1,2,2**i)
        pairs[:,0,:]+=pairs[:,1,:]
    numerator=sum((-1)**(j.bit_count()-1)*int(counts[j])**t for j in range(1,2**k))
    f=F(numerator, int(counts[0])**t)
    assert 0<=f<=1
    return dict(fraction=str(f),decimal=float(f),above_064=f>F(16,25))


def examine(N,reps=120000):
    prime,_=factor_tables(2*N)
    primes=np.flatnonzero(prime)
    base=primes[primes>N]
    t=(N.bit_length()-1)//3
    K=2**t
    edges=get_edges(N,prime)
    f=forest_list(edges,K)
    g,tri=dense_list(edges,K)
    assert len(f)==len(g)==K
    vertices=sorted({p for e in f+g for p in e})
    ids={v:i for i,v in enumerate(vertices)}
    # Precompute the actual Legendre signs by marking the quadratic residues.
    signs=np.zeros((len(vertices),len(base)),np.uint8)
    for i,v in enumerate(vertices):
        residues=np.zeros(v,np.uint8)
        k=np.arange(1,1+v//2,dtype=np.int64)
        residues[k*k%v]=1
        signs[i]=residues[base%v]
        for j in range(min(len(base),8)):
            assert (pow(int(base[j]),(v-1)//2,v)==1)==bool(signs[i,j])
    lists=[]
    for rows in (f,g):
        for p,q in rows:
            assert prime[p] and prime[q] and p<q and not prime[p*q] and prime[N-p*q]
        lists.append(np.array([(ids[p],ids[q]) for p,q in rows]).T)
    seed=20261212+N
    rng=np.random.default_rng(seed)
    hits=np.zeros(2,dtype=int)
    ideal=np.zeros(2,dtype=int)
    for offset in range(0,reps,4000):
        n=min(4000,reps-offset)
        sample=rng.integers(0,len(base),size=(t,n))
        codes=np.zeros((len(vertices),n),np.uint16)
        for vector in sample:
            codes*=2
            codes+=signs[:,vector]
        iid=rng.integers(K,size=codes.shape,dtype=np.uint16)
        for i,(a,b) in enumerate(lists):
            hits[i]+=np.any(codes[a]==codes[b],axis=0).sum()
            ideal[i]+=np.any(iid[a]==iid[b],axis=0).sum()
    return dict(N=N,t=t,K=K,eligible_edges=len(edges),dense_triangles=tri,
                prime_pool=len(base),actual_prime_pairs_in_lists=0,
                reps=reps,seed=seed,ideal_forest_exact=1-(1-1/K)**K,
                test_forest_mc=hits[0]/reps,test_dense_mc=hits[1]/reps,
                independent_forest_mc=ideal[0]/reps,independent_dense_mc=ideal[1]/reps,
                test_forest_exact=exact_fraction(signs,lists[0],t),
                test_dense_exact=exact_fraction(signs,lists[1],t),
                forest=f,dense=g)


if __name__=='__main__':
    samples=(10000,30030,65536,100000,120120,262144,400024,1000000,1048576)
    print(json.dumps(dict(constants=certify(),samples=[examine(n) for n in samples]),indent=2))
