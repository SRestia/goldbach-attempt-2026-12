"""Exact signed sieve comparison. Run with python -B check.py."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
from math import isqrt, log, ceil, gcd
from fractions import Fraction as F
import numpy as np


def root(n, k):
    x = int(n ** (1/k))
    while (x+1)**k <= n:
        x += 1
    while x**k > n:
        x -= 1
    return x


def bucket(p, n):
    return 2 * (int(p**9 > n) + int(p**9 > n*n)) + int(p % 4 == 3)


def short_part(n, z, T):
    # Here T<z, so a(d)=0 for 2<=d<=T and a(1)=-1.
    assert T < z
    mu = [1]*(T+1)
    phi = list(range(T+1))
    last = [0]*(T+1)
    for p in range(2, T+1):
        if last[p] == 0:
            for k in range(p, T+1, p):
                mu[k] *= -1 if k%(p*p) else 0
                phi[k] -= phi[k]//p
                last[k] = p
    low = [F(0)]*6
    for k in range(2, T+1):
        if not mu[k] or gcd(k,n)>1:
            continue
        for d in range(1, T//k+1):
            if not mu[d] or gcd(k,d)>1:
                continue
            end = (n-2)//d
            u = (n*pow(d,-1,k))%k
            cnt = (end-u)//k+1-int(d==1 and u==1)
            units = sum(mu[i]*(end//i) for i in range(1,k+1) if k%i==0)-int(d==1)
            low[bucket(last[k],n)] += mu[k]*mu[d]*(cnt-F(units,phi[k]))
    return low


def run(n, spf):
    z = root(n, 3)
    T = n//(8*ceil(log(n))**4)
    low = short_part(n,z,T)
    V, model = F(1), [F(0)]*6
    for p in range(3,z+1,2):
        if spf[p]==p and n%p:
            loss = V/(p-1)
            model[bucket(p,n)] += loss
            V -= loss
    assert sum(model)+V==1
    # Odd rough endpoints. Nonzero weights on the left only here.
    m = (2*np.flatnonzero(spf[3:n-1:2]>z)+3).astype(np.int32)
    f = spf[m]
    prime = f==m
    r = n-m
    s = spf[r]
    good = s>z
    pair = (r==s)&good
    both = prime & pair
    semi2 = (~prime)&good&(~pair)
    tags = np.array([bucket(i,n) for i in range(z+1)],dtype=np.int8)
    small = tags[s[~good]]
    # Extend the random choice on primes multiplicatively, with each
    # noncentral prime pair receiving a single randomly chosen member.
    rng = np.random.default_rng(n)
    w = np.ones(n,dtype=np.int8)
    ps = m[prime]
    w[ps] = 2*rng.integers(0,2,len(ps),dtype=np.int8)
    left = m[both & (m<r)]
    w[n-left]=2-w[left]
    if prime.size and n//2>z and spf[n//2]==n//2:
        w[n//2]=0
    assert not np.any(w[m[both]]*w[r[both]])
    x = r[good]
    y = s[good]
    t = x//y
    two = (t>1)&(t!=y)
    last_tags = lambda arr: 4+((arr%4)==3).astype(np.int8)
    outputs = {}
    for name in ('P','U','V0','V2'):
        a = np.where(prime,1,-1).astype(np.int8)
        if name=='U':
            a *= w[f]*w[m//f]
        elif name.startswith('V'):
            a[prime & (s==r)]=int(name[1])
        A = int(a.sum())
        assert A>0
        W = np.bincount(small,weights=a[~good],minlength=6).astype(np.int64)
        h = np.ones(len(x),dtype=np.int8)
        if name=='U':
            mid = np.where(t==y,w[y]**2,w[y])
            h = w[y]*w[t]
            W += np.bincount(last_tags(y),weights=a[good]*(1-mid),minlength=6).astype(np.int64)
            W += np.bincount(last_tags(t[two]),weights=(a[good]*(mid-h))[two],minlength=6).astype(np.int64)
        C = int((a[good]*h).sum())
        assert A-sum(map(int,W))==C
        if name!='U':
            assert C==int(both.sum())*(int(name[1]) if name!='P' else 1)-int(semi2.sum())
        else:
            assert C<=0
        score = [6*(int(W[i])-A*model[i]-low[i])/(A*V) for i in range(6)]
        outputs[name] = (max(score),C,A,score,sum(map(abs,low))/(A*V))
    return outputs, (int(both.sum()),int(semi2.sum()),T,z)


def direct(n, spf):
    # Independent verification: expand the left by Dirichlet inversion
    # and count CRT solutions without enumerating prime pairs.
    z = root(n,3)
    b = [0]*(n-1)
    c = [0]*(n-1)
    last = [0]*(n-1)
    b[1], c[1] = 1,-1
    for d in range(2,n-1):
        p = int(spf[d])
        e = d//p
        last[d] = max(last[e],p)
        b[d] = -b[e] if p<=z and e%p else 0
        c[d] = (-c[e] if e%p else 0) if p<=z else (-2 if e%p else -1)*c[e]
    A = sum(c[d]*((n-2)//d-int(d==1)) for d in range(1,n-1))
    W = [0]*6
    V, model = F(1),[F(0)]*6
    for p in range(3,z+1,2):
        if spf[p]==p and n%p:
            model[bucket(p,n)] += V/(p-1)
            V -= V/(p-1)
    for k in range(2,n-1):
        if not b[k] or gcd(k,n)>1:
            continue
        i = bucket(last[k],n)
        for d in range(1,n-1):
            if c[d] and gcd(d,k)==1:
                u = (n*pow(d,-1,k))%k
                W[i] -= b[k]*c[d]*(((n-2)//d-u)//k+1-int(d==1 and u==1))
    low = short_part(n,z,n//(8*ceil(log(n))**4))
    scores = [6*(W[i]-A*model[i]-low[i])/(A*V) for i in range(6)]
    out = run(n,spf)[0]["P"]
    assert (A-sum(W),A,scores)==out[1:4]
    print("CRT verified",n,A,A-sum(W))


if __name__=='__main__':
    ns = sorted({b+2*i for b in (10**6,2**21,2**22,10**7,2**24) for i in range(10)})
    spf = np.arange(max(ns)+1,dtype=np.int32)
    for p in range(isqrt(max(ns)),1,-1):
        spf[p*p::p]=p
    for n in (1000, 1728, 2198, 4096, 5000):
        direct(n,spf)
    results = []
    for n in ns:
        o, info = run(n,spf)
        results.append((n,o))
        if n%1000000==0 or n&(n-1)==0:
            print(n,info,[(k,round(float(v[0]),6),v[1],v[2]) for k,v in o.items()],flush=True)
    for name in o:
        data = [(vec[name][0], n) for n,vec in results]
        print(name, 'pass',sum(v<=F(4,5) for v,n in data),'of',len(ns),
              'min/max',[(float(v),n) for v,n in [min(data),max(data)]],
              'max low',float(max(vec[name][4] for n,vec in results)),
              'below -0.8',sum(min(vec[name][3]) < F(-4,5) for n,vec in results),
              'range of minima', [float(f(min(vec[name][3]) for n,vec in results)) for f in [min,max]])
    for n,o in results:
        if n in (max(results,key=lambda row:row[1]['P'][0])[0],2**24):
            print(n,'P scores',[round(float(x),6) for x in o['P'][3]])
