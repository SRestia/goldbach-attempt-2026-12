"""Outward integer bounds for shape coefficients and finite frequency samples."""
from fractions import Fraction as F
import json
import math
import numpy as np
from jiu1_r2_check import factor_tables, ceil_radical


def integrals():
    Q=100000
    scale=10**14
    end=8*Q
    grid=np.arange(end+1,dtype=np.int64)
    lower=[None,scale*(grid>=Q)]
    upper=[None,lower[1]]
    for j in range(2,8):
        start=j*Q+1
        index=grid[start:]-Q
        a,b=np.zeros_like(grid),np.zeros_like(grid)
        a[start:]=np.cumsum(lower[-1][index-1]//index)
        b[start:]=np.cumsum((upper[-1][index]+index-2)//(index-1))
        assert np.all(a<=b) and 0<=b[-1]<10**16
        lower.append(a)
        upper.append(b)
    alpha=F(249,500)
    def h(bound,j,x):
        assert int(Q*x)==Q*x
        return F(int(bound[j][int(Q*x)]),scale)
    def coef(k,u,v,low):
        down,up=(lower,upper) if low else (upper,lower)
        c0=sum(h(up,j,u) for j in range(2,k+1))
        c1=sum(h(down,j,v) for j in range(1,k))
        B=2*sum(h(down,j,u*alpha) for j in [2,4,6])
        U=2*sum(h(up,j,v*alpha) for j in [1,3,5,7])
        tail=2*sum(j*h(up,j,u) for j in range(k+1,u))
        return (B-c0*U/c1-tail)/alpha
    out=[]
    for k,u,v,k0,k1 in [(4,7,8,26985,26996),(5,8,8,78489,78501),
                        (6,7,6,16403,16412),(7,8,7,66435,66446)]:
        lo=coef(k,u,v,True)
        hi=coef(k,u,v,False)
        assert F(k0,100000)<lo<hi<F(k1,100000)
        out.append(dict(k=k,u=u,v=v,lo=str(lo),hi=str(hi),
                        lower=float(lo),upper=float(hi)))
    X0=F(13,2)
    main=2*sum(h(lower,j,X0*alpha) for j in [2,4,6])/alpha
    tail=2*sum(h(upper,j,X0) for j in [4,5,6])/alpha
    mass_lo=sum(h(lower,j,X0) for j in [2,3])
    mass_hi=sum(h(upper,j,X0) for j in [2,3])
    assert main>F(32334,10000) and tail<F(4952,10000)
    assert F(2526,1000)<mass_lo<mass_hi<F(2527,1000)
    assert main-tail>F(2738,1000)
    return dict(shape=out,short=dict(main_lo=str(main),tail_hi=str(tail),
                difference_lo=str(main-tail),difference=float(main-tail),
                mass_bounds=[float(mass_lo),float(mass_hi)]))


def sample(N,prime,omega,least):
    # At these sizes (log N)^6>N. Every admissible member has exactly two
    # prime factors. Thus all four k choices coincide, and d>1 must be prime.
    L=math.log(N)
    y=int(L*L)
    assert y**3>N
    D=ceil_radical(N,249,500)
    D-=int(D**500>N**249)
    E=(least[1:N]>y)&(omega[1:N]>=2)&(omega[1:N]<=5)
    divN=[]
    x=N
    while x>1:
        p=int(least[x])
        divN.append(p)
        E[p-1::p]=False
        while x%p==0:
            x//=p
    T=E & prime[N-1:0:-1]
    ec,tc=int(E.sum()),int(T.sum())
    rows=[]
    for p in np.flatnonzero(prime[:D+1]).tolist():
        if p<=y or N%p==0:
            continue
        cols=(int(E[p-1::p].sum()),int(T[p-1::p].sum()))
        # Independent enumeration using the other prime factor.
        q=np.flatnonzero(prime[:(N-1)//p+1])
        q=q[(q>y)&(N%q!=0)]
        assert cols==(len(q),int(prime[N-p*q].sum()))
        rows.append((p,*cols))
    a=sum(abs(tc*e-ec*t) for p,e,t in rows)
    S=1.32*math.prod((p-1)/(p-2) for p in divN if p!=2)
    X=1<<(N.bit_length()-1)
    w=ceil_radical(X,2,13)
    rough=(least[1:N]>=w)&prime[N-1:0:-1]
    for p in divN:
        rough[p-1::p]=False
    bycount=np.bincount(omega[1:N][rough],minlength=7)
    assert not np.any(bycount[7:])
    T23=int(bycount[2]+bycount[3])
    R=int(np.count_nonzero(prime[1:N]&prime[N-1:0:-1]))
    M=S*N/math.log(X)**2
    short=dict(X=X,z=w,counts_by_Omega=bycount.tolist(),R=R,
               T23=T23,T23_per_M_upper=T23/M,tail_per_M_upper=sum(bycount[4:].tolist())/M,
               R_per_M_upper=R/M)
    return dict(N=N,Y=y,D=D,E=ec,T=tc,rows=len(rows),sum_abs_numerator=a,short=short,
                sum_abs_denominator=ec,L1_per_T=a/(ec*tc) if tc else None,
                L1_per_M_upper=a/ec/(S*N/(L*L)) if ec else None)


if __name__=='__main__':
    ns=[200000,200048,400024,500000,1000000,1500000,2000000,
        3003000,4000000,5000020,8000000,10000000,12000000]
    top=max(ns)
    prime,omega=factor_tables(top)
    least=np.arange(top+1,dtype=np.int32)
    for p in np.flatnonzero(prime[:math.isqrt(top)+1])[::-1].tolist():
        least[p*p::p]=p
    print(json.dumps(dict(interval_bounds=integrals(),
                         samples=[sample(n,prime,omega,least) for n in ns]),
                     indent=2))
