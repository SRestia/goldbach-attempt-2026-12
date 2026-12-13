"""Integer rectangle sums. Logarithmic areas summed in floating point.

With python -B, no files are written. Exact integers are used for the Euler
product inequalities, the rectangle counts and the checks of their signs.
"""
import json
import math
from fractions import Fraction as F

import numpy as np
from jiu1_r2_check import factor_tables


def euler_bounds(limit=10000):
    prime,_ = factor_tables(limit)
    s, d = F(2), F(1)
    for p in np.flatnonzero(prime[3:]).tolist():
        p += 3
        s *= 1-F(1,(p-1)**2)
        if p>=7:
            d *= 1+F(2,(p+1)*(p-2))
    # Telescoping over all integers controls the lower product.
    s *= 1-F(1,limit)
    # exp(t) <= 1/(1-t) for 0 <= t < 1.
    d /= 1-F(2,limit-2)
    assert s>F(132,100) and d-1<F(122,1000)
    assert 3*F(8,30)**2/s<F(162,1000)
    assert (1-F(162,1000)-F(3001,1000)*F(122,1000))>F(47,100)
    assert F(47,100)*s-F(3,8)>F(24,100)
    return dict(limit=limit, S_lower=float(s), beta_upper=float(d-1),
                crt_error_coefficient_upper=float(3*F(8,30)**2/s))


def factor_pairs(n):
    return [(d,n//d) for d in range(1,math.isqrt(n-1)+1) if n%d==0]


def field(N):
    prime,omega=factor_tables(N)
    lam=np.where(omega%2==0,1,-1).astype(np.int32)
    indices=np.arange(N+1)
    ok=np.gcd(indices,30)==1
    F1=np.zeros(N+1)
    B1=np.zeros(N+1)
    for d in range(1,math.isqrt(N)+1):
        if not ok[d]:
            continue
        m=np.arange(d+1,N//d+1)
        F1[d*m] += .5*lam[d]*np.log(m/d)
    F1[~ok]=0
    G1=F1*lam
    for p in np.flatnonzero(prime & ok).tolist():
        t=p
        while t<=N:
            j=np.arange(1,math.isqrt(N//t)+1)
            B1[j*j*t] += math.log(p)
            t*=p*p
    B1[~ok]=0
    assert np.max(abs(F1-G1-B1))<1.e-10
    def con(f,g):
        return float(np.sum(f[1:N]*g[N-1:0:-1]))
    signed_u=con(G1,G1)
    signed_v=con(G1,F1)
    primes_only=np.zeros(N+1)
    primes_only[prime & ok]=np.log(indices[prime & ok])
    pwr=con(B1,B1)
    pp=con(primes_only,primes_only)
    assert abs(pwr-(con(F1,F1)+signed_u-2*signed_v))<1e-7
    return lam,ok,dict(F_F=con(F1,F1),G_G=signed_u,G_F=signed_v,
                       B_B=pwr,prime_log=pp,extra=pwr-pp,
                       R=int(np.count_nonzero(prime & prime[::-1])))


def rectangles(N):
    lam,ok,check=field(N)
    # A term is constant on [d,m) x [e,n). Use a sweep over all exact
    # horizontal endpoints, with difference arrays on the vertical axis.
    events={}
    space={1,N}
    num=0
    for x in np.flatnonzero(ok & ok[::-1]).tolist():
        left=factor_pairs(x)
        right=factor_pairs(N-x)
        for d,m in left:
            for e,n in right:
                u=int(lam[m]*lam[n])
                v=int(lam[m]*lam[e])
                events.setdefault(d,[]).append((e,n,u,v))
                events.setdefault(m,[]).append((e,n,-u,-v))
                space.update([e,n])
                num+=1
    edges=np.array(sorted(space))
    widths=np.log(edges[1:]/edges[:-1])
    lookup={k:i for i,k in enumerate(edges.tolist())}
    changes=np.zeros((2,len(edges)),np.int32)
    areas=np.zeros(2)
    signed=np.zeros(2)
    peak=np.zeros(2,dtype=np.int64)
    prev=1
    for r,corners in sorted(events.items()):
        if r>prev:
            vals=changes[:,:-1].cumsum(axis=1,dtype=np.int32)
            ab=np.abs(vals)
            peak=np.maximum(peak,ab.max(axis=1))
            dr=math.log(r/prev)
            signed+=dr*np.sum(vals*widths,axis=1)
            areas+=dr*np.sum(ab*widths,axis=1)
        for e,n,u,v in corners:
            i,j=lookup[e],lookup[n]
            changes[0,i]+=u
            changes[0,j]-=u
            changes[1,i]+=v
            changes[1,j]-=v
        prev=r
    assert not changes.any()
    signed/=4
    assert max(abs(signed[0]-check['G_G']),abs(signed[1]-check['G_F']))<1.e-7
    J=float((areas[0]+2*areas[1])/4)
    loss=(J-signed[0]+2*signed[1])/2
    assert loss>=-1.e-7
    # 1.32 is a rigorously rounded-down constant for the infinite product.
    s_low=1.32*math.prod((p-1)/(p-2) for p in range(3,N+1) if N%p==0
                        and all(p%k!=0 for k in range(2,math.isqrt(p)+1)))
    return dict(N=N,rectangles=num,breakpoints=len(space),J=J,J_over_N=J/N,
                loss=float(loss),loss_ratio_rounded_up=float(loss/(s_low*N)),
                signed_test=bool(loss<=.40*s_low*N),singular_lower=s_low,
                H=bool(J<=.375*N),peak_U=int(peak[0]),peak_V=int(peak[1]),
                stronger_box_test=bool(max(peak)<=N/(2*math.log(N)**2)),**check)


if __name__=='__main__':
    samples=(1000,2048,5000,6000,10000,15016,20000,30030,50000,65536,100000,120120)
    additional=(16382,25004,27244,35714,40040,48620,72912,88888,99990,131072,153154,175432)
    print(json.dumps(dict(constants=euler_bounds(),samples=[rectangles(n) for n in samples],
                          additional=[rectangles(n) for n in additional]),indent=2))
