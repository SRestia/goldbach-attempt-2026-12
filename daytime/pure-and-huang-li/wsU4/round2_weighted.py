"""Weighted product-sector variant.
Run python -B round2_weighted.py for rigorous integral constants.
Optional python -B round2_weighted.py 12 24 round2_weighted.jsonl
certifies finite P2w, P3w using the same integer NTTs and log bounds.
"""
import sys
import math
import json
import time
from fractions import Fraction as F
import numpy as np
from numba import njit
from round2_product_cert import (MODS, test, build_ntt, primes_to, twin_constant,
                                 labels, recover, make_logs, Q, Z)


def integral_bounds(B=100000, den=10**14):
    # All values of A_j are enclosed on a mesh of width 1/B.
    assert B % 1000 == 0
    top = 5*B
    lo = [None, [0]*B+[den]*(top+1-B)]
    hi = [None, lo[1].copy()]
    for j in (2,3,4):
        a = [0]*(top+1)
        b = [0]*(top+1)
        for k in range(j*B+1,top+1):
            a[k] = a[k-1]+lo[j-1][k-B-1]//(k-B)
            b[k] = b[k-1]+(hi[j-1][k-B]+k-B-2)//(k-B-1)
        lo.append(a)
        hi.append(b)
    # Logarithms of the thresholds are multiples of 1/B.
    A, V, T = B//10, 23*B//100, 499*B//1000
    def ceil(a,b):
        return (a+b-1)//b
    assert T*B % A == 0
    s = T*B//A
    lower = F(2*B*(lo[2][s]+lo[4][s]),T*den)
    sub = 0
    coeff = [0]*5
    for k in range(A,V):
        # t in [k/B,(k+1)/B]. Use separate lower bounds for the
        # two positive factors of the denominator and an upper numerator.
        sub += ceil(B*(den+hi[3][ceil((T-k)*B,A)]),k*(T-k-1))
        for j in (2,3,4):
            coeff[j] += ceil(B*hi[j-1][ceil((B-k)*B,V)],k*(B-k-1))
    lower -= F(sub,den)
    Cu = [F(2*hi[j][ceil(B*B,V)]+coeff[j],2*den) for j in (2,3,4)]
    margin = lower-F(281,100)-F(2000,499)*Cu[2]
    assert lower > F(3028662,10**6)
    assert Cu[0] < F(1702793,10**6)
    assert Cu[1] < F(715316,10**6)
    assert Cu[2] < F(39205,10**6)
    assert margin > F(61530,10**6)
    return dict(grid=B,den=den,lower_millionths=int(lower*10**6),
                C_upper_millionths=[math.ceil(v*10**6) for v in Cu],
                margin_lower_millionths=int(margin*10**6))


@njit(cache=False)
def penalty(x,ps,z,y):
    # Only the values 0,1,2 are needed. Work in doubled weights.
    out = np.full(x//2,2,dtype=np.uint8)
    for p0 in ps:
        p = np.int64(p0)
        if p < z:
            continue
        if p >= y:
            break
        for i in range(p//2,x//2,p):
            if out[i] > 0:
                out[i] -= 1
    return out


def certify(k,ntt,tc):
    x = 1<<k
    z,y = 2,2
    while z**10 < x:
        z += 1
    while y**100 < x**23:
        y += 1
    ps = primes_to(x)[1:]
    lg = make_logs(x)
    kind,num,den = labels(x,ps,z)
    doubled = penalty(x,ps,z,y)
    p,q = MODS[0][0], MODS[1][0]
    assert (p-1)%x == (q-1)%x == 0 and x*34*Q < p*q
    mods = []
    for run,multiply in ntt:
        g = np.zeros(x,dtype=np.int32)
        g[ps//2] = lg[ps]
        run(g, False)
        for j in (2,3):
            h = np.zeros(x,dtype=np.int32)
            h[:x//2] = doubled*(kind==j)
            run(h,False)
            multiply(h,g)
            run(h,True)
            mods.append(h[x//4:x//2].copy())
            del h
        del g
    ans = dict(k=k,count=x//4,z=z,y=y)
    for i in (0,1):
        a = recover(mods[i],mods[i+2],p,q,pow(p,-1,q))
        assert int(a.max()) < x*34*Q
        if k <= 17:
            for ii in (0,9,77,len(a)//2,len(a)-1):
                n = x//2 + 2*(ii+1)
                v = 0
                for w in ps:
                    if w>=n:
                        break
                    t = (n-int(w))//2
                    if kind[t] == i+2:
                        v += int(doubled[t])*int(lg[w])
                assert v == int(a[ii])
        lim = 198 if i==0 else 83
        low = high = fail = unknown = worst = 0
        err = 2*len(ps)
        for j, a0 in enumerate(a):
            n = x//2+2*(j+1)
            g = int(lg[n])
            c0 = max(0,int(a0)-err)*(g-1)*int(den[j])*Z
            c1 = (int(a0)+err)*(g+1)*int(den[j])*Z
            d0 = 2*tc[1]*int(num[j])*Q*Q*n
            d1 = 2*tc[0]*int(num[j])*Q*Q*n
            if c0*100 > lim*d0:
                fail += 1
            elif c1*100 > lim*d1:
                unknown += 1
            low = max(low,c0*10**6//d0)
            t = (c1*10**6+d1-1)//d1
            if t > high:
                high,worst = t,n
        ans["P"+str(i+2)+"w"] = dict(low=low,high=high,n_upper=worst,
                                       fail=fail,unknown=unknown)
    return ans


if __name__ == "__main__":
    print(json.dumps(integral_bounds()),flush=True)
    if len(sys.argv)>1:
        start,stop = map(int,sys.argv[1:3])
        assert 12 <= start <= stop <= 24
        ntt = [build_ntt(p,g) for p,g in MODS]
        test(ntt)
        tc = twin_constant()
        out = open(sys.argv[3],"x",encoding="ascii") if len(sys.argv)>3 else None
        for k in range(start,stop+1):
            t = time.perf_counter()
            row = certify(k,ntt,tc)
            row["seconds"] = round(time.perf_counter()-t,3)
            msg = json.dumps(row)
            if out is not None:
                print(msg,file=out,flush=True)
            print(msg, flush=True)
        if out is not None:
            out.close()
