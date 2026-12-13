"""Finite certificates for the conditional Ramsey reduction.

Each color is applied to the least prime divisor of an integer. Primes <=Y
get separate labels. Primes >X share a reserved label. The remaining labels
are explicitly checked on every pair r<s with Y<r<s<=X.
"""
from __future__ import annotations
import argparse
from math import isqrt, log
import json
import numpy as np
from rough_positive import odd_primes


def cubert(n):
    y = int(round(n**(1/3)))
    while y**3 > n:
        y -= 1
    while (y+1)**3 <= n:
        y += 1
    return y


def first_fit(adj, order):
    labels = [-1] * len(adj)
    for i in order:
        forbidden = {labels[j] for j in np.flatnonzero(adj[i])}
        k = 0
        while k in forbidden:
            k += 1
        labels[i] = k
    return labels


def quadratic_labels(n, vertices, z, prime):
    """Explicit quadratic congruence construction. Does not use the graph."""
    small = [q for q in range(3,z+1,2) if prime[q//2]]
    marked = set()
    for q in small:
        for a in vertices:
            b,rem = divmod(n-q,a)
            if rem == 0 and b in vertices and a!=b:
                marked.add(a)
                marked.add(b)
    classes = {}
    exceptional = []
    labels = []
    for a in vertices:
        key = None
        if a not in marked:
            for q in small:
                if (n-a*a)%q == 0:
                    key = (q,a%q)
                    break
            if key is None:
                exceptional.append(a)
        if key is None:
            key = (0,a)
        labels.append(classes.setdefault(key,len(classes)))
    return labels,len(marked),len(exceptional)


def check_labels(adj,labels):
    a=np.asarray(labels)
    assert np.all(a>=0)
    assert not np.any(adj & (a[:,None]==a[None,:]))


def certificate(n, prime):
    assert n%2 == 0 and n>=1000
    x,y = isqrt(n),cubert(n)
    z = isqrt(x)
    small = [2]+[q for q in range(3,y+1,2) if prime[q//2]]
    vertices = [q for q in range(y+1,x+1) if q%2 and prime[q//2]]
    a=np.asarray(vertices,dtype=np.int64)
    adj=np.array([prime[(n-r*a)//2] for r in vertices])
    np.fill_diagonal(adj,False)
    qlabs,marked,exceptional = quadratic_labels(n,vertices,z,prime)
    check_labels(adj,qlabs)
    # A separate finite optimization. The analytic argument uses qlabs only.
    order=np.argsort(-adj.sum(axis=0)).tolist()
    greedy=first_fit(adj,order)
    check_labels(adj,greedy)
    labels=min([greedy,qlabs],key=lambda v:max(v))
    extra=len(small)+1
    used = extra + max(labels)+1
    k = int(n**.5 / log(n)**1.5)
    # Count ordered prime pairs independently of both colorings.
    pairs=int(np.count_nonzero(prime[:n//2] & prime[n//2-1::-1]))
    # Every additional witness for these colorings would give an edge inside
    # a listed middle class, even if the atoms are arbitrary coprime integers.
    c=np.bincount(labels).astype(np.int64)
    return dict(N=n,Y=y,X=x,Z=z,K=k,early_colors=len(small),middle=len(vertices),
                edges=int(adj.sum()//2),marked=marked,exceptional=exceptional,
                quadratic_color_count=extra+max(qlabs)+1,
                total_colors=used,within_budget=bool(used<=k),
                same_color_distinct_middle_products=int(sum(c*(c-1)//2)),
                same_color_edges=0,ordered_prime_pairs=pairs,
                middle_primes=vertices,quadratic_labels=qlabs,compressed_labels=labels)


if __name__ == "__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("centers",nargs="*",type=int,
                    default=[1<<i for i in range(20,29)])
    ns=ap.parse_args().centers
    prime=odd_primes(max(ns))
    print(json.dumps([certificate(n,prime) for n in ns],separators=(",",":")))
