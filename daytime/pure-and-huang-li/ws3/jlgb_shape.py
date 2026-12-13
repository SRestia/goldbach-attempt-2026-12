"""Exact finite tests of the mean and variance of total prime factor counts.

Records t=1, 1/2 and 1/4. Exact Fractions decide all signs in the csv;
only the decimal displays are rounded.
"""
from collections import Counter
import csv
from fractions import Fraction as Q
import math
from pathlib import Path
import numpy as np
from jlgb_rough import least_factor_odd


def params(n):
    j=(n.bit_length()-1).bit_length()-1
    z=int(n**(10/43))
    while (z+1)**43<=n**10:
        z+=1
    while z**43>n**10:
        z-=1
    assert 2**(2**j)<=n<2**(2**(j+1))
    return j,z


def trial(m,z):
    k=h=0
    a=m
    d=2
    while d*d<=m:
        while m%d==0:
            m//=d
            k+=1
            h+=int(d<=z)
        d+=1
    if m>1:
        k+=1
        h+=int(m<=z)
    return k,h if a>z else 0


def omega_odd(limit):
    sp=least_factor_odd(limit)
    val=np.ones(len(sp),dtype=np.uint8)
    val[0]=0
    # If 3^j <= n < 3^(j+1) then its smaller cofactor is < 3^j.
    lo=3
    while lo<=limit:
        a=lo//2
        b=min(len(sp),3*lo//2)
        for t in range(a,b,500000):
            d=sp[t:min(b,t+500000)]
            loc=np.flatnonzero(d)+t
            val[loc]+=val[((2*loc+1)//sp[loc])//2]
        lo*=3
    return val


def hist(n,om):
    j,z=params(n)
    h=np.zeros(n//2,dtype=np.uint8)
    for p in range(3,z+1,2):
        if om[p//2]!=1:
            continue
        u=p
        while u<n:
            h[u//2::u]+=1
            u*=p
    h[:(z+1)//2]=0
    # m=2i+1 and N-m=2(N/2-i-1)+1, both >=3.
    freq=np.zeros(32*32,dtype=np.int64)
    for i in range(1,n//2-1,500000):
        b=min(n//2-1,i+500000)
        keep=om[n//2-b:n//2-i][::-1]==1
        k=om[i:b].astype(np.int32)*32+h[i:b]
        freq+=np.bincount(k[keep],minlength=len(freq))
    k2,h2=trial(n-2,z)
    freq[32*k2+h2]+=1
    rows={divmod(int(i),32):int(freq[i]) for i in np.flatnonzero(freq)}
    if n<=65536:
        alt=Counter(trial(n-p,z) for p in range(2,n-1) if trial(p,z)[0]==1)
        assert rows==alt
    assert all(k<=h0+4 or (h0==0 and 2**k<=z) for k,h0 in rows)
    A=[Q(0) for _ in range(max(k for k,_ in rows)+1)]
    for (k,h0),v in rows.items():
        A[k]+=Q(v,j**(2*h0))
    assert A[1]==rows.get((1,0),0)
    return j,z,rows,A


def moments(A,t,zero=False):
    w=[(k,b*t**(k-1)) for k,b in enumerate(A) if k and not (k==1 and zero)]
    F=sum(v for k,v in w)
    mean=sum(k*v for k,v in w)/F
    var=sum(k*k*v for k,v in w)/F-mean**2
    score=2*var-7*(mean-2)
    C=sum((7*(k-2)-2*(k-2)**2)*v for k,v in w if k>=3)
    assert C+F*(score+2*(mean-2)**2)==(0 if zero else 9*A[1])
    return F,mean,var,score,C


def dec(v):
    return round(float(v),9)


def soft(n,z,rows):
    # Rational analogue of log log N, adapted to the local density.
    j=1+sum((Q(1,d-1) for d in range(3,z+1,2) if n%d and trial(d,z)[0]==1),Q(0))
    A=[Q(0) for _ in range(max(k for k,_ in rows)+1)]
    for (k,h),v in rows.items():
        A[k]+=Q(v)/(2*j)**(h+max(h-2,0))
    out=[n,dec(j),int(A[1])]
    for t in [Q(1),Q(1,2),Q(1,4)]:
        f,m,v,s,c=moments(A,t)
        s0=moments(A,t,True)[3]
        out.extend([dec(f),dec(m),dec(v),dec(s),dec(s0),dec(c),
                    int(s+t**3/125>=0),int(s0+t**3/125>=0)])
    return out


def run():
    ns=sorted({2**k+b for k in range(12,25) for b in (-2,0,2)}|
              {210*2**i for i in range(5,17)}|
              {8552,27908,10**6,2**26,32248292,21891812,30356618,16828052,
               29333304,20420400,9699690,19399380,38798760,58198140,63063000,51051000})
    om=omega_odd(max(ns))
    data=[]
    data2=[]
    for n in ns:
        j,z,histogram,A=hist(n,om)
        data2.append(soft(n,z,histogram))
        F,M,V,S,C=moments(A,Q(1))
        S0=moments(A,Q(1),True)[3]
        S2=moments(A,Q(1,2))[3]
        S4=moments(A,Q(1,4))[3]
        S20=moments(A,Q(1,2),True)[3]
        S40=moments(A,Q(1,4),True)[3]
        P=sum(histogram.values())
        mid=sum(count for (k,h),count in histogram.items() if h==2 and 3<=k<=5)
        quartic=histogram.get((6,2),0)
        row=[n,j,z,P,int(A[1]),mid,quartic,dec(F),dec(M),dec(V),dec(S),
             dec(S0),dec(S2),dec(S20),dec(S4),dec(S40),dec(C),int(C>0),
             int(S>=0),int(S2>=0),int(S4>=0),int(S0>=0)]
        data.append(row)
        if n in (8552,9699690,2**26,32248292) or C<=0:
            print(row,flush=True)
    print('total',len(data),'C>0, score>=0 at t=1,1/2,1/4, zero>=0 at 1',
          [sum(r[-5+i] for r in data) for i in range(5)])
    print('min true',min(data,key=lambda a:a[10]))
    print('max zero',max(data,key=lambda a:a[11]))
    out=Path(__file__).with_name('jlgb_shape.csv')
    with out.open('w',newline='',encoding='utf-8') as f:
        wr=csv.writer(f)
        wr.writerow(['N','J','floor_z','prime_trials','R','h2_k345','h2_k6',
                     'F1','M1','V1','score1','zero1','score_half','zero_half',
                     'score_quarter','zero_quarter','C1','C_positive',
                     'pass_1','pass_half','pass_quarter','zero_pass_1'])
        wr.writerows(data)
    with Path(__file__).with_name('jlgb_soft.csv').open('w',newline='',encoding='utf-8') as f:
        wr=csv.writer(f)
        wr.writerow(['N','local_factor','R']+
                    [s+'_'+tag for tag in ['one','half','quarter']
                     for s in ['F','M','V','S','S0','C','pass','pass0']])
        wr.writerows(data2)
    print('soft tests',len(data2))
    for j in [3,11,19]:
        print(j,'pass/pass0',sum(d[j+6] for d in data2),sum(d[j+7] for d in data2))
        print('min S, max S0, min C',min((d[j+3],d[0]) for d in data2),
              max((d[j+4],d[0]) for d in data2),min((d[j+5],d[0]) for d in data2))
    print('soft last',data2[-1])


if __name__=='__main__':
    run()
