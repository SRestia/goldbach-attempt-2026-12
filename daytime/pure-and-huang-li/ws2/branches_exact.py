"""Exact arithmetic for the two possible signs of one fresh modulus.

For each N the entire double-prime stratum is removed first. Build bit masks
of surviving rows and evaluate the probabilities over *all* prefix strings,
including all their possible auxiliary prime moduli, by inclusion-exclusion.
"""
from fractions import Fraction
from math import log
import argparse
import json
import numpy as np
from signs_positive import rows
from rough_positive import odd_primes


def residue(ell,values):
    # Vectorized quadratic reciprocity. ell is an array of primes > m.
    # Return True for +1. All labels m are odd and squarefree.
    v=np.ones(len(ell),dtype=np.bool_)
    for m in values:
        r=3
        while m>1:
            if not m%r:
                w=np.zeros(r,dtype=bool)
                i=np.arange(1,r,dtype=np.int64)
                w[(i*i)%r]=True
                v^=~w[ell%r]
                if r%4==3:
                    v^=(ell%4==3)
                m//=r
            r+=2
    return v


def zeta(hist,k):
    # Number of masks that contain each specified submask.
    for i in range(k):
        s=1<<i
        cube=hist.reshape(-1,2*s)
        cube[:,:s]+=cube[:,s:]
    return hist.tolist()


def masks(n):
    S,A,B,R=rows(n)
    groups=[(int(m),) for m in S]+[(int(a),int(b)) for a,b in zip(A,B)]
    assert 1<=len(groups)<=21
    Y=n**3
    prime=odd_primes(2*Y+2)
    ell=np.flatnonzero(prime).astype(np.int32)*2+1
    ell=ell[(ell>=Y)&(ell<=2*Y)]
    plus=np.zeros(len(ell),dtype=np.int32)
    minus=np.zeros_like(plus)
    for i,group in enumerate(groups):
        good=[residue(ell,[m]) for m in group]
        plus|=(np.logical_and.reduce(good).astype(np.int32)<<i)
        minus|=(np.logical_and.reduce([~g for g in good]).astype(np.int32)<<i)
        for j in [0,len(ell)//2,len(ell)-1]:
            q=int(ell[j])
            assert all((pow(m,(q-1)//2,q)==1)==bool(g[j])
                       for m,g in zip(group,good))
    assert not np.any(plus & minus)
    return groups,R,len(S),len(A),plus,minus


def evaluate(n):
    groups,R,a,b,pos,neg=masks(n)
    r=len(groups)
    h=1<<r
    single=zeta(np.bincount(pos,minlength=h)+np.bincount(neg,minlength=h),r)
    anysign=zeta(2*np.bincount(pos|neg,minlength=h),r)
    denom=single[0]
    assert denom==anysign[0]==2*len(pos)
    t=(n*n-1).bit_length()
    P=U=0
    for mask in range(1,h):
        if not single[mask]:
            continue
        count=pow(single[mask],t)
        if not mask.bit_count()%2:
            count=-count
        P+=count*single[mask]
        U+=count*anysign[mask]
    D=pow(denom,t+1)
    W=2*P-U
    assert 0<=W<=P<=D and P>0
    p,u=Fraction(P,D),Fraction(W,D)
    deficit=1-u/(p*p)
    return dict(N=n,t=t,K=1<<t,Y=n**3,auxiliary_primes=len(pos),
                removed_ordered_R=R,labels=groups,one=a,two=b,p_num=P,
                u_num=W,denominator=D,p=float(p),u=float(u),
                deficit=float(deficit),deficit_scaled=float(a*deficit),
                half_target=log(n)/(2*n),criterion_holds_without_double_zero=(
                    float(u)>=(1-log(n)/(2*n))*max(float(p),2**-t)**2))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('centers',nargs='*',type=int,default=[
        24,30,34,40,48,50,56,60,64,70,72,80,84,90,96,100,110,120,128,144,160,180])
    args=ap.parse_args()
    print(json.dumps([evaluate(n) for n in args.centers],indent=2))

