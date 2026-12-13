"""Controls and an analytic dual on the whole domain. Run after verify.py."""
from collections import defaultdict
import json
import sys
from functools import lru_cache
from itertools import combinations
from math import prod
from search import data, np
from verify import arb,log,psi,N,L,primes

@lru_cache(None)
def w(e):
    if e<=1278:return arb(1)
    if e>3468:return arb(0)
    t=(49-100*log(e)/L)/6
    a=(-1/t).exp()
    return a/(a+(-1/(1-t)).exp())
def D(b):
    # right endpoint composite, thus Lambda=0 on this domain
    r=prod(b)
    return -sum((-1)**k*w(prod(t))*log(r//prod(t)) for k in range(len(b)+1)
                for t in combinations(b,k) if prod(t)<=3468)
def bin64(p):
    return ((p**8).bit_length()-1)//3
def run():
    assert __debug__
    E=data()
    print('all rough squarefree composite pairs',len(E))
    assert len(E)==107096
    low=arb('1.32003')
    high=arb('1.32036')
    partial=2*prod(1-arb(1)/(p-1)**2 for p in primes if p>2)
    assert low<partial*4095/4096<partial<high
    groups=defaultdict(lambda:[[],[]])
    raw=arb(0)
    upper=arb(0)
    joint=defaultdict(arb)
    active=0
    # For every edge the dual uses ordinary rows with coefficient -log b.
    for m,a,b in E:
        band=sum((log(t) for t in a if 243<=t<=1278),arb(0))
        if band>0:
            s=sum(map(psi,a))
            d=abs(D(b))
            raw+=abs(1-s)*band*d
            upper+=s*band*d
            if s>0:
                active+=1
                for p in a:
                    if p<=75:
                        for q in a:
                            if 243<=q<=1278:joint[p*q]+=psi(p)*log(q)*d
        if len(a)==len(b)==2 and a[0]>75 and b[0]<=1278 and b[1]>3468:
            key=tuple(map(bin64,(*a,m,*b,N-m)))
            groups[key][int(band>0)].append((log(m)*log(b[0]),band*log(b[0]),m))
    print('dual residual support (before D)',active,'raw box',2*raw/(low*N),'dual bound',2*upper/(low*N))
    assert active==9271 and 2*raw/(low*N)<arb('.178117') and 2*upper/(low*N)<arb('.024746')
    assert abs(sum(joint.values())-upper)<arb('1e-30')
    rem=upper
    for cut in sorted(joint):
        before=rem
        rem-=joint[cut]
        if 2000*rem<N*low:break
    assert 2000*before>N*low and 2000*rem<N*low
    chosen=sorted(q for q in joint if q<=cut)
    assert cut==45251 and len(chosen)==1264 and 2*rem/(N*low)<arb('.000992')
    chosen_set=set(chosen)
    print('first certified cut under fixed S lower bound',cut,len(chosen),2*before/(N*low),2*rem/(N*low))
    cert={'original':[[p,'-log(b)'] for p in primes if 243<=p<=1278],
          'additional':[[p*q,p,q,'psi(x_p)*log(b)'] for p in primes if 29<=p<=75
                        for q in primes if 243<=q<=1278 and p*q in chosen_set],
          'additional_columns':['d','p','b','coefficient'],'cut':cut}
    if '--emit-dual' in sys.argv:
        with open('dual.json','w',encoding='ascii') as f:json.dump(cert,f)
    with open('dual.json',encoding='ascii') as f:
        assert json.load(f)==cert
    assert sorted(row[0] for row in cert['additional'])==chosen
    for cut in [3769,20000,30000,40000,45000,50000,55000,60000,65000,70000,93221]:
        tail=sum((w for q,w in joint.items() if q>cut),arb(0))
        print('cut',cut,'joint rows',sum(q<=cut for q in joint),'remaining bound',2*tail/(N*low))
    # Greedy selection by float keys only. Each accepted interpolation is certified by Arb.
    gain=arb(0)
    used=set()
    for neg,pos in groups.values():
        neg.sort(key=lambda t:float(t[0]))
        pos.sort(key=lambda t:-float(t[1]))
        l=0; r=len(neg)-1
        for w0,y,m in pos:
            if l>=r:break
            a,_,i=neg[l]
            b,_,j=neg[r]
            if a+arb('1e-9')<w0<b-arb('1e-9'):
                t=(b-w0)/(b-a)
                assert 0<t<1
                assert not used.intersection([m,i,j])
                used.update([m,i,j])
                gain+=y
                l+=1; r-=1
    edges=sum(len(a)+len(b) for a,b in groups.values())
    print('old support, cells, triples',edges,len(groups),len(used)//3)
    assert (edges,len(groups),len(used))==(41197,9410,1002)
    lo=2*gain/(N*high)
    hi=2*gain/(N*low)
    print('old certified range',lo,hi,'nominal',float(2*gain/N)/1.320323631693739)
    assert arb('.001018')<lo<hi<arb('.001020')
    # A source-only control. Leave every composite-pair edge as it is.
    isprime=np.ones(N,dtype=bool)
    isprime[:2]=False
    for p in primes:isprime[p*p::p]=False
    m=np.flatnonzero(isprime[3:N//2:2])*2+3
    pairs=m[isprime[N-m]]
    shadow=isprime.copy()
    shadow[N-pairs]=False
    new_count=int(np.count_nonzero(shadow[m]&shadow[N-m]))
    print('prime pairs',len(pairs),'U-like zero pairs (remove upper partner)',new_count)
    assert len(pairs)==45746 and new_count==0
    # Formula for the enlarged set of short rows.
    small=[p for p in primes if 29<=p<=75]
    band=[p for p in primes if 243<=p<=1278]
    print('primes in small window and band',len(small),len(band),'joint rows',len(small)*len(band),
          'limits',min(small)*min(band),max(small)*max(band))
if __name__=='__main__':run()
