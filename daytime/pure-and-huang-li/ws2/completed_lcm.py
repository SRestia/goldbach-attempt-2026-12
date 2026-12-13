"""The unthinned moment in completed_lcm_lower.md.

The small examples integrate over all pairs of auxiliary primes using
bitset products. Larger examples enumerate exactly the principal triples
without visiting all triples or auxiliary primes. The latter are tests
of the combinatorial part, not evaluations of the full moment.
"""
import argparse
from fractions import Fraction as Q
from math import gcd,lcm,prod,isqrt,log
from itertools import combinations
from collections import Counter
import json
import numpy as np
from lcm_branch import qr_tables


def prime_factors_and_squarefree(limit):
    smallest=np.zeros(limit+1,dtype=np.int32)
    bad=np.zeros(limit+1,dtype=bool)
    for r in range(3,isqrt(limit)+1,2):
        if smallest[r]:
            continue
        smallest[r*r::2*r]=np.where(smallest[r*r::2*r]>0,smallest[r*r::2*r],r)
        bad[r*r::2*r*r]=True
    return smallest,bad


def list_factors(m,spf):
    a=[]
    while m>1:
        d=int(spf[m]) or m
        m//=d
        a.append(d)
    return a


def records(n,spf,bad):
    # For the specified computation range z<2. Check the theoretical bound.
    assert n<2**100000 and n%2==0
    res={}
    pairs=[]
    B=0
    for x in range(3,n//2+1,2):
        y=n-x
        if bad[x] or bad[y] or (x!=y and gcd(x,y)>1):
            continue
        multiplicity=1+(x!=y)
        B+=multiplicity*(x*y)**2
        if spf[x]==spf[y]==0:
            pairs.append((x,y))
        else:
            d=lcm(x,y)
            assert d not in res
            res[d]=(x,y,multiplicity)
    return res,pairs,Q(B,n**4)


def principal_triples(n,rows,spf):
    # For d3 largest, h=gcd(d2,d3)>sqrt(d3). Write h=s*t with
    # s|x2, t|(N-x2). Given s and t, CRT determines 0<x2<h.
    ans=[]
    for d3,(x,y,c) in rows.items():
        if x==y:
            continue
        factors=list_factors(x,spf)+list_factors(y,spf)
        root=isqrt(d3)
        def choices(j,s,t,left):
            if s*t*left<=root:
                return
            if j<len(factors):
                p=factors[j]
                sub=left//p
                yield from choices(j+1,s*p,t,sub)
                yield from choices(j+1,s,t*p,sub)
                yield from choices(j+1,s,t,sub)
            elif t!=1 and s*t<d3:
                yield s,t
        for s,t in choices(0,1,1,d3):
            h=s*t
            z=s*((n*pow(s,-1,t))%t)
            if z>=x or z<=1:
                continue
            d2=z*(n-z)
            if d2 not in rows or gcd(d2,d3)!=h:
                continue
            d1=(d2//h)*(d3//h)
            if d1 in rows and d1<d2:
                ans.append((d1,d2,d3))
    assert len(ans)==len(set(ans))
    return sorted(ans)


def brute(rows):
    ds=sorted(rows)
    ans=[]
    for j,c in enumerate(ds):
        for b in ds[:j]:
            a=b*c//gcd(b,c)**2
            if a in rows and a<b:
                ans.append((a,b,c))
    return sorted(ans)


def exact(n,rows,B,pairs):
    labels=list(rows)
    masks=[]
    for d,mask in qr_tables(n,rows):
        assert d==labels[len(masks)]
        count=len(mask)
        masks.append(int.from_bytes(np.packbits(mask,bitorder='little').tobytes(),'little'))
    common=lcm(n*n,*labels)
    c=[rows[d][2]*(d*(common//(n*n))+common//d) for d in labels]
    I=range(len(c))
    def summation(mask):
        return (count-2*mask.bit_count())**2
    a1=sum(c[i]*summation(masks[i]) for i in I)
    squares=sum(v*v for v in c)
    a2=squares*count**2+2*sum(c[i]*c[j]*summation(masks[i]^masks[j])
                              for i,j in combinations(I,2))
    a3=sum(c[i]*(3*squares-2*c[i]**2)*summation(masks[i]) for i in I)
    a3+=6*sum(c[i]*c[j]*c[k]*summation(masks[i]^masks[j]^masks[k])
              for i,j,k in combinations(I,3))
    out={'auxiliary_count':count}
    for t,R in [('zero',0),('unit',1),('actual',sum(1+(x!=y) for x,y in pairs))]:
        r=R*(common+common//(n*n))
        V=Q(r**3*count**2+3*r*r*a1+3*r*a2+a3,common**3*count**2)/B
        out[t]=[V.numerator,V.denominator]
        out[t+'_ratio']=float(V)
    return out


def run(n,spf,bad):
    rows,pairs,B=records(n,spf,bad)
    tri=principal_triples(n,rows,spf)
    if n<=32768:
        assert tri==brute(rows)
    if n%4==0:
        assert not tri
    V=lambda d: rows[d][2]*(d/(n*n)+1/d)
    mass=sum(6*prod(V(d) for d in a) for a in tri)
    out=dict(N=n,labels=len(rows),prime_pairs=sum(1+(x!=y) for x,y in pairs),
             B=[B.numerator,B.denominator],ordinary_triples=len(tri),
             principal_over_B=mass/float(B),
             peak_large_roles=max(Counter(x for v in tri for x in v[1:]).values(),default=0),
             triples=tri,threshold=(log(log(n))/log(n))**.25)
    if n<=240:
        out['exact']=exact(n,rows,B,pairs)
    return out


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('centers',type=int,nargs='*',default=[
        48,56,64,72,80,96,100,110,120,128,144,146,160,178,180,200,226,240,
        274,514,1042,2066,4106,8258,16418,32768,32834,65578,131074,262202,524306])
    args=ap.parse_args()
    spf,bad=prime_factors_and_squarefree(max(args.centers))
    print(json.dumps([run(n,spf,bad) for n in args.centers],separators=(',',':')))

