"""Direct finite checks of the central split, long rows and prime sums."""
import json
import math

import numpy as np
from jiu1_r2_check import factor_tables


def table(N):
    prime,omega=factor_tables(N)
    mu=np.where(omega%2==0,1,-1).astype(np.int16)
    mu[0]=0
    von=np.zeros(N+1)
    for p in np.flatnonzero(prime).tolist():
        mu[p*p::p*p]=0
        q=p
        while q<=N:
            von[q]=math.log(p)
            q*=p
    return prime,mu,von


def floor_radical(N,a,b):
    d=int(N**(a/b))
    p=N**a
    while (d+1)**b<=p:
        d+=1
    while d**b>p:
        d-=1
    return d


def check(N):
    X=N
    D=floor_radical(X,249,500)
    Z=floor_radical(X,1003,1000)
    hcut=floor_radical(X,1,1000)
    if hcut**1000<X:
        hcut+=1
    prime,mu,von=table(N)
    U=np.zeros(N+1)
    logs=np.log(np.maximum(1,np.arange(N+1)))
    for d in range(1,D+1):
        if mu[d]:
            U[d::d]+=mu[d]*logs[1:N//d+1]
    V=U-von
    def conv(f,h):
        return float(np.sum(f[1:N]*h[N-1:0:-1]))
    G=conv(von,von)
    prime_log=conv(von*prime,von*prime)
    known=2*conv(U,von)-conv(U,U)
    tail=conv(V,V)
    assert abs(G-known-tail)<1.e-7
    assert np.max(abs(V[prime]))<1.e-8
    raw_mu=mu.tolist()
    c0,c1,c2=[],[],[]
    counts=[0,0,0]
    energy=0
    long_rows=0
    maxr=(N-2*(D+1))//(D+1)
    for r in range(2,maxr+1):
        for s in range(r,(N-r*(D+1))//(D+1)+1):
            h=math.gcd(r,s)
            if N%h:
                continue
            u,v=r//h,s//h
            d0=((N//h)*pow(u,-1,v)-D-1)%v + D+1
            dmax=(N-s*(D+1))//r
            if d0>dmax:
                continue
            mult=1 if r==s else 2
            central=long=length=0
            sign=0
            for d in range(d0,dmax+1,v):
                e=(N-r*d)//s
                assert r*d+s*e==N and d>D and e>D
                if d*e<=Z:
                    counts[0]+=mult
                    central+=raw_mu[d]*raw_mu[e]
                    if sign==1:
                        sign=2
                else:
                    assert sign!=2
                    sign=1
                    long+=raw_mu[d]*raw_mu[e]
                    length+=1
            scale=mult*math.log(r)*math.log(s)
            c0.append(central*scale)
            if length<hcut:
                counts[1]+=length*mult
                c1.append(long*scale)
            else:
                long_rows+=mult
                counts[2]+=length*mult
                energy+=mult*long*long
                c2.append(long*scale)
    blocks=[math.fsum(c) for c in (c0,c1,c2)]
    assert abs(sum(blocks)-tail)<1.e-7
    return dict(N=N,D=D,Z=Z,min_long_length=hcut,
                R=int(np.count_nonzero(prime & prime[::-1])),
                prime_log=prime_log,weighted_total=G,known=known,
                tail_by_convolution=tail,central=blocks[0],short=blocks[1],long=blocks[2],
                factorization_counts=counts,long_rows=long_rows,
                long_sum_of_squares=energy,
                max_identity_error=max(abs(G-known-tail),abs(sum(blocks)-tail)))


if __name__=='__main__':
    print(json.dumps([check(n) for n in (10000,30030,65536,100000,120120,200048,400024,1000000)],indent=2))
