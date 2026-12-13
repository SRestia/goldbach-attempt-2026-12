"""Third moments of the LCM character statistic, averaged exactly.

For each product of labels, an integer XOR bitset gives the single-prime
character sum. Its square gives the double-prime sum. The power of q only
counts distinct labels in the product. There is no enumeration of random
thinnings and no sampling error.
"""
from __future__ import annotations
import argparse
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt
import json
import numpy as np
from lcm_branch import labels,qr_tables


def rational(f):
    return [f.numerator,f.denominator]


def moments(n,D,keys,neg,denom,w,q):
    # coefficients first for label 1, then the nonempty labels
    idx=len(w)
    assert idx==len(neg)==len(keys)
    c2=c3=c1=t3=0
    for i in range(idx):
        c1+=w[i]*(denom-2*neg[i].bit_count())**2
        c2+=w[i]**2*denom**2
        c3+=w[i]**3*(denom-2*neg[i].bit_count())**2
    pair2=pair3=triple3=0
    for i,j in combinations(range(idx),2):
        pair2+=2*w[i]*w[j]*(denom-2*(neg[i]^neg[j]).bit_count())**2
        pair3+=3*w[i]*w[j]*(w[i]*(denom-2*neg[j].bit_count())**2+
                               w[j]*(denom-2*neg[i].bit_count())**2)
    for i,j,k in combinations(range(idx),3):
        bits=neg[i]^neg[j]^neg[k]
        triple3+=6*w[i]*w[j]*w[k]*(denom-2*bits.bit_count())**2
        if i and bits==0 and isqrt(keys[i]*keys[j]*keys[k])**2==keys[i]*keys[j]*keys[k]:
            t3+=6*w[i]*w[j]*w[k]
    mu=q*c1/denom**2
    second=(q*c2+q**2*pair2)/denom**2
    third=(q*c3+q**2*pair3+q**3*triple3)/denom**2
    if second:
        scaled=n*float(third)/float(second)**1.5
    else:
        scaled=None
    return dict(coefficients=w,mean=rational(mu),second=rational(second),third=rational(third),
                n_scaled_ratio=scaled,principal_positive_triple=t3,
                pass_half=bool(third>0 and 4*n*n*third**2>second**3))


def evaluate(n):
    rows,pairs=labels(n)
    keys=[1]+list(rows.keys())
    R=sum(1+(x!=y) for x,y in pairs)
    w=[1+(x!=y) for x,y,p in rows.values()]
    ws=[a*(-1 if e[2]%4==3 else 1) for a,e in zip(w,rows.values())]
    neg=[0]
    for d,mask in qr_tables(n,rows):
        assert keys[len(neg)]==d
        denom=len(mask)
        neg.append(int.from_bytes(np.packbits(mask,bitorder='little').tobytes(),'little'))
    q=Q(isqrt(isqrt(n-1))+1,n)
    variants={'actual':[R]+w,'unit_atom':[1]+w,'zero_atom':[0]+w,'signed_zero':[0]+ws}
    return dict(N=n,q=rational(q),K=len(keys)-1,Y=n**3,count_aux=denom,labels=keys,
                **{name:moments(n,rows,keys,neg,denom,b,q) for name,b in variants.items()})


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('centers',type=int,nargs='*',default=[
        30,34,40,48,50,56,60,64,70,72,80,84,90,96,100,110,120,128,144,160,180,200,240])
    args=ap.parse_args()
    print(json.dumps([evaluate(n) for n in args.centers],separators=(',',':')))

