# -*- coding: utf-8 -*-
"""signed 41–42: exact small-box checks, integer arithmetic only."""
from collections import Counter, defaultdict
from math import gcd, isqrt

def prime(p):
    return p > 1 and all(p % d for d in range(2, isqrt(p)+1))

def d42(N,M,Y,primes):
    T,H = N//(4*M),N//(4*Y)
    def ok(b): return gcd(b,N)==1 and (not primes or prime(b))
    mm = [m for m in range(M,2*M) if ok(m)]
    aa = [a for a in range(Y,2*Y) if ok(a)]
    at_h = defaultdict(list)
    for m in mm:
        for a in aa:
            if gcd(m,a)>1: continue
            start=T+(N*pow(m,-1,a)-T)%a
            for s in range(start,2*T,a):
                h=(N-m*s)//a
                if H<=h<2*H and gcd(s*h,N)==1:
                    assert m*s+a*h==N and gcd(s,h)==1
                    at_h[h].append((s,m,a))
    counts=Counter()
    paths=defaultdict(list)
    for h,edges in at_h.items():
        assert len(set(s for s,m,a in edges))==len(edges)
        counts["edges"]+=len(edges)
        for s,m,a in edges:
            for t,r,b in edges:
                P,Q,C=m*b,a*r,a-b
                assert Q*t==P*s+N*C
                paths[s,t].append((P,Q,C,m,a,r,b))
    exact_trace=sum(len(entries)**2 for entries in paths.values())
    nontriv=set()
    for (s,t),entries in paths.items():
        for P,Q,C,m,a,r,b in entries:
            for U,V,F,n,c,k,d in entries:
                delta=Q*U-P*V
                assert delta%N==0
                D=delta//N
                assert D*s==C*V-F*Q and D*t==C*U-F*P
                if D:
                    assert (m,a,r,b,n,c,k,d) not in nontriv
                    nontriv.add((m,a,r,b,n,c,k,d))
                    counts["neq"]+=1
                    if len({m,a,r,b,n,c,k,d})==8:
                        counts["neq_disjoint"]+=1
                else:
                    counts["eq"]+=1
                    if s!=t and (m,a,r,b)!=(n,c,k,d):
                        counts["eq_proper"]+=1
    assert counts["eq"]+counts["neq"]==exact_trace
    assert len(nontriv)==counts["neq"]
    print("B",N,M,Y,"prime" if primes else "unit",exact_trace,dict(counts))

def d41(N,M,Y):
    T=N//(4*M)
    mm = [m for m in range(M,2*M) if prime(m) and N%m]
    aa = [a for a in range(Y,2*Y) if prime(a) and N%a]
    at_h = defaultdict(list)
    for m in mm:
        for a in aa:
            if m==a: continue
            start=T+(N*pow(m,-1,a)-T)%a
            for ell in range(start,2*T,a):
                h=(N-m*ell)//a
                if h>0 and gcd(ell,N)==1:
                    at_h[h].append((m,ell,a))
    K=defaultdict(list)
    counts=Counter()
    both=Counter()
    db=Counter()
    for h,edges in at_h.items():
        for m,ell,a in edges:
            for r,s,b in edges:
                if a==b: continue
                assert gcd(m,s)==gcd(r,ell)==1
                assert a*r*s%N==b*m*ell%N
                i,j=(m,s),(r,ell)
                K[i].append((j,b,a))
                both[i,a,b]+=1
                db[i,b]+=1
    assert max(both.values(),default=0)<=1
    assert all((i,a,b) in K[j] for i in K for j,b,a in K[i])
    m2=Counter()
    for ((m,s),b),v in db.items():
        m2[m,b]+=v*v
    exact_trace=0
    for i in K:
        p2=defaultdict(list)
        for j,b,a in K[i]:
            for k,c,d in K[j]:
                p2[k].append((b*c,a*d))
        for k,entries in p2.items():
            exact_trace+=len(entries)**2
            for P,Q in entries:
                for U,V in entries:
                    assert (P*V-Q*U)%N==0
                    counts["eq" if P*V==Q*U else "neq"]+=1
    assert exact_trace==counts["eq"]+counts["neq"]
    print("K",N,M,Y,exact_trace,dict(counts),"edges",sum(both.values()),
        "maxDb",max(db.values(),default=0),
        "maxS2",max(m2.values(),default=0),"T",T)

if __name__=="__main__":
    for N,M,Y in ((10006,18,14),(26522,26,21),(68222,36,30),
                  (96742,42,16),(122498,44,37),(229258,54,22)):
        assert N>M*M*Y and M>=Y
        for prime_only in [False,True]:
            d42(N,M,Y,prime_only)
        d41(N,M,Y)

    for N,M,Y in ((1000006,97,89),(2050598,120,100),(2050598,210,29)):
        assert N>M*M*Y and M>=Y
        d42(N,M,Y,True)
        d41(N,M,Y)
