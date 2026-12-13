"""Rational sieve constants, finite composite tables and pointwise checks."""
from fractions import Fraction as F
from math import isqrt
import json
import numpy as np
from jiu1_r2_check import factor_tables,ceil_radical


def certificate():
    Q=100000
    scale=10**14
    alpha=F(249,500)
    grid=np.arange(20*Q+1,dtype=np.int64)
    lo=scale*(grid>=Q)
    hi=lo.copy()
    cells={k:[] for k in [20*Q,11*Q,996000,547800]}
    for j in range(1,20):
        for x,cell in cells.items():
            cell.append((int(lo[x]),int(hi[x])))
        if j==19:
            break
        start=(j+1)*Q+1
        inds=grid[start:]-Q
        a,b=np.zeros_like(grid),np.zeros_like(grid)
        a[start:]=np.cumsum(lo[inds-1]//inds)
        b[start:]=np.cumsum((hi[inds]+inds-2)//(inds-1))
        assert np.all(a<=b) and np.all(a>=0) and np.all(b<10**16)
        lo,hi=a,b
    def get(x,sieve):
        rows=cells[x]
        if sieve:
            return (2*F(sum(p for p,q in rows[1::2]),scale)/alpha,
                    2*F(sum(q for p,q in rows[::2]),scale)/alpha)
        return tuple(F(sum(c[i] for c in rows),scale) for i in [0,1])
    actual=[get(20*Q,False),get(11*Q,False),get(996000,True),get(547800,True)]
    stated=[(1122913,1122925),(617602,617609),(1122914,1122924),(617311,617899)]
    boxes=[(F(a,10**5),F(b,10**5)) for a,b in stated]
    for (a,b),(x,y) in zip(boxes,actual):
        assert a<x<y<b
    (a,A),(b,B),(l,r),(v,w)=boxes
    km=4*v-2*r-4*B*w+4*b*l-A*r
    kp=4*w-2*l-4*b*v+4*B*r-a*l
    tm,tp=a*l-2*r,A*r-2*l
    eta=F(8,1000)
    c=(km-eta*tp)/(1+eta)
    lower=F(1,2)-kp/(2*tm)
    assert c>F(65,1000) and lower>F(4948,10000)
    need=(kp-eta*tm)/(1+eta)
    assert need<F(244,1000)
    freq18=v-F(118,100)*(B-1)*(r-v)/(a-B)
    freq15=v-F(115,100)*(B-1)*(r-v)/(a-B)
    assert freq18>F(615,10000) and freq15>F(21,100)
    return dict(bounds=[[str(x),str(y)] for x,y in actual],
                K_range=[float(km),float(kp)],T0_range=[float(tm),float(tp)],
                R_coefficient=float(c),minimum_agreement=float(lower),
                needed_to_force_agreement=float(need),
                high_to_low_118=float(freq18),high_to_low_115=float(freq15))


def case(N,prime,least):
    X=1<<(N.bit_length()-1)
    z=ceil_radical(X,1,20)
    w=ceil_radical(X,1,11)
    # Disallow all n<=w; hence every prime left is in the high bin.
    ps=prime[1:N].copy()
    ps[:w]=False
    A=least[1:N]>=z
    A[:w]=False
    B=A & (least[1:N]>=w)
    f=2*B.astype(np.int32)-A.astype(np.int32)
    E=f-ps.astype(np.int32)
    assert not np.any(E[prime[1:N]])
    high=E==1
    low=E==-1
    dot=lambda a,b:int(a@b[::-1])
    count=lambda a,b:int(np.count_nonzero(a&b[::-1]))
    hh,hl,lh,ll=count(high,high),count(high,low),count(low,high),count(low,low)
    assert hl==lh
    T=hh+hl+lh+ll
    R=count(ps,ps)
    K=2*dot(f,ps)-dot(f,f)
    T0=count(A,A)-2*count(A,ps)
    assert T==T0+R and R==K+hh+ll-hl-lh
    h=int(np.count_nonzero(high[:N-1-w]))
    l=int(np.count_nonzero(low[:N-1-w]))
    hp=count(high,ps)
    lp=count(low,ps)
    assert hp==count(B,ps)-R and lp==count(A,ps)-count(B,ps)
    ratio=hp*l/(lp*h) if lp*h else None
    return dict(N=N,X=X,z=z,w=w,HH=hh,HL=hl,LH=lh,LL=ll,
                T=T,R_cut=R,K=K,T0=T0,agreement=(hh+ll)/T,
                reaches_0496=(hh+ll)*125>=62*T,h=h,l=l,hp=hp,lp=lp,
                prime_frequency_ratio=ratio)


if __name__=='__main__':
    cert=certificate()
    ns=[30030,100000,200048,400024,500000,1000000,
        1048576,1201200,1500000,2000000,3003000,4194304,
        5000020,8000000,10000000,12000000]
    top=max(ns)
    p,_=factor_tables(top)
    least=np.arange(top+1,dtype=np.int32)
    for q in np.flatnonzero(p[:isqrt(top)+1])[::-1].tolist():
        least[q*q::q]=q
    print(json.dumps(dict(certificate=cert,tests=[case(n,p,least) for n in ns]),indent=2))
