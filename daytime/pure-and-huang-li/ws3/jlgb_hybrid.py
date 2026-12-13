"""Exact finite checks for the two thresholds, N^(1/10) and N^(10/43)."""
from fractions import Fraction as Q
from pathlib import Path
import csv
import numpy as np
from jlgb_shape import omega_odd, params, moments, trial, dec


def power_floor(n,a,b):
    f=int(n**(a/b))
    target=n**a
    while (f+1)**b<=target:
        f+=1
    while f**b>target:
        f-=1
    return f


def finite(n,omega):
    _,z=params(n)
    Z=power_floor(n,1,10)
    cut=power_floor(n,9,10)
    cut+=int(cut**10<n**9)
    B=1+sum((Q(1,q-1) for q in range(3,z+1,2) if omega[q//2]==1 and n%q),Q(0))
    H=np.zeros(n//2,dtype=np.uint16)
    for d in range(3,z+1,2):
        if omega[d//2]!=1:
            continue
        q=d
        while q<n:
            H[q//2::q]+=1+(d<=Z)*32
            q*=d
    # Low 5 bits store Omega_{<z} and the remaining bits Omega_{<Z}.
    # uint16 accommodates up to 31 copies of each count here.
    hist=np.zeros(32*32,dtype=np.int64)
    special=np.zeros(32,dtype=np.int64)
    rough=np.zeros(32,dtype=np.int64)
    for i in range(1,n//2-1,500000):
        b=min(n//2-1,i+500000)
        p=omega[n//2-b:n//2-i][::-1]==1
        idx=np.flatnonzero(p)+i
        k=omega[idx].astype(np.int32)
        f=H[idx]
        h=f%32
        h0=f//32
        large=(idx>=cut//2)
        special+=np.bincount(k[(h==3)&(h0==2)&large],minlength=32)
        # For the rough count remove p dividing N, as in the theorem.
        take=large&(h0==0)
        ix=idx[take]
        rough+=np.bincount(k[take][n%(n-2*ix-1)!=0],minlength=32)
        h[idx<(z+1)//2]=0
        hist+=np.bincount(32*k+h,minlength=1024)
    k,h=trial(n-2,z)
    h0=trial(n-2,Z)[1]
    hist[32*k+h]+=1
    if n-2>=cut and h==3 and h0==2:
        special[k]+=1
    assert not int(special[:4].sum()) and not int(special[7:].sum())
    if n<=65536:
        ref=[0]*32
        check=[0]*32
        for p in range(2,n-1):
            if trial(p,z)[0]!=1:
                continue
            m=n-p
            if m<cut:
                continue
            k,h=trial(m,z)
            h0=trial(m,Z)[1]
            if h0==2 and h==3:
                check[k]+=1
            if not h0 and n%p:
                ref[k]+=1
        assert list(rough)==ref and list(special)==check
    A=[Q(0)]*32
    for j in np.flatnonzero(hist):
        k,h=divmod(int(j),32)
        A[k]+=int(hist[j])/(2*B)**(h+max(h-2,0))
    for k in range(4,7):
        A[k]+=int(special[k])/(10000*B*B)
    F,M,V,S,C=moments(A,Q(1))
    S0=moments(A,Q(1),True)[3]
    C34=5*A[3]+6*A[4]
    stats=[]
    for t in [Q(1),Q(1,2),Q(1,4)]:
        e=t**3/125+(t**2-t**3)/4000000
        stats.extend([int(moments(A,t)[3]>=-e),int(moments(A,t,True)[3]>=-e)])
    return [n,Z,z,int(A[1]),int(rough.sum()),int(rough[1]),int(rough[2]),
            *(int(v) for v in special[4:7]),
            *map(dec,(F,M,V,S,S0,C,C34)),*stats]


def run():
    with Path(__file__).with_name('jlgb_shape.csv').open(encoding='utf-8') as f:
        ns=[int(row['N']) for row in csv.DictReader(f)]
    om=omega_odd(max(ns))
    assert max(ns)<3**31
    rows=[finite(n,om) for n in ns]
    with Path(__file__).with_name('jlgb_hybrid.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f)
        w.writerow(['N','floor_Z','floor_z','R','rough_total','rough_prime',
                    'rough_two','modified_four','modified_five','modified_six',
                    'F','M','V','S','S0','C','C34',
                    'pass1','zero1','passhalf','zerohalf','passquarter','zeroquarter'])
        w.writerows(rows)
    print('N, changed, passes',len(rows),sum(sum(d[7:10])>0 for d in rows),
          [sum(d[j] for d in rows) for j in range(17,23)])
    print('min true S, max zero S',min((d[13],d[0]) for d in rows),
          max((d[14],d[0]) for d in rows))
    print('last',rows[-1])


if __name__=='__main__':
    run()
