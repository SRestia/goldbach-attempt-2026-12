"""Audit of two-bin shadows on ordered decompositions. No random estimates."""
import json
import math
from fractions import Fraction
import numpy as np
from jiu1_r2_check import factor_tables,ceil_radical
from jiu1_cubes import partners,find_cube,audit
from jiu1_verify import factor_data


def ratio(a,b):
    a,b=int(a),int(b)
    return dict(same=a,total=b,fraction=str(Fraction(a,b)) if b else None,
                rate=float(a/b) if b else None)


def inspect(N,p,omega,first):
    X=1<<(N.bit_length()-1)
    z,w=ceil_radical(X,1,20),ceil_radical(X,1,11)
    pr=p[1:N]
    pp=pr&pr[::-1]
    big=pp.copy()
    big[:N//2-1]=False
    kept=pr&~big
    assert not np.any(kept&kept[::-1])
    # No h-deleted prime can occur in a composite below N.
    assert np.all(2*(np.flatnonzero(big)+1)>=N)
    codes=np.zeros(N-1,dtype=np.int8)
    codes[first[1:N]>=z]=2
    codes[first[1:N]>=w]=1
    codes[(codes>0)&(omega[1:N]%2!=0)]+=2
    codes[pr]=5
    codes[:w]=0
    cross=np.bincount(6*codes+codes[::-1],minlength=36).reshape(6,6)
    assert np.all(cross==cross.T)
    def cell(a,b):
        return ratio(sum(cross[i,j] for i in a for j in b if (i-j)%2==0),
                     sum(cross[i,j] for i in a for j in b))
    c=[1,2,3,4]
    plus=[1,2]; minus=[3,4]
    allrows=c+[5]
    raw=cell(c,c)
    even=cell(plus,plus)
    mix=cell(plus,minus)
    odd=cell(minus,minus)
    one=cell(plus,c)
    assert one==ratio(even['same']+mix['same'],even['total']+mix['total'])
    U,T=raw['same'],raw['total']
    h=int(cross[5,1]+cross[5,3])
    l=int(cross[5,2]+cross[5,4])
    r=int(cross[5,5])
    diagonal=int(pr[N//2-1] and N//2>w)
    ext=cell([1,3],[1,3])
    assert ext['rate']==1.0
    # Relabeling all deleted primes as high non-primes is a different experiment.
    def reclassify(deleted):
        keep=codes.copy()
        keep[(keep==5)&deleted]=1
        keep[keep==5]=0
        eligible=(keep!=0)&(keep[::-1]!=0)
        match=(keep%2)==(keep[::-1]%2)
        return ratio((eligible&match).sum(),eligible.sum())
    largest=pr&np.isin(codes[::-1],[1,3,5])
    smallest=big|(pr&np.isin(codes[::-1],[2,4]))
    for mask in (largest,smallest):
        rem=pr&~mask
        assert not np.any(rem&rem[::-1])
    relabeled=dict(only_big=reclassify(big),all=reclassify(pr),
                   max=reclassify(largest),min=reclassify(smallest))
    assert relabeled['only_big']==ratio(U+diagonal,T+diagonal)
    assert relabeled['all']==cell(allrows,allrows)
    assert relabeled['max']==ratio(U+2*h+r,T+2*h+r)
    assert relabeled['min']==ratio(U+diagonal,T+diagonal+2*l)
    # A nonnegative row weight depending only on the two parities must vanish at --.
    best=max([x for x in [even,mix] if x['total']],key=lambda x:Fraction(x['fraction']))
    out=dict(N=N,X=X,z=z,w=w,true_R=int(pp.sum()),cut_R=r,
             prime_after_h=0,diagonal=diagonal,classes=['other','H+','L+','H-','L-','prime'],
             cross=cross.tolist(),raw=raw,weighted=dict(one_plus=one,both_plus=even,
             mixed=mix,minus_minus_diagnostic=odd,max_parity_only=best,
             h_kill_low=ext),reclassified=relabeled)
    if N==1000000:
        out['signed_cube']=cube_case(N,p,first,codes,raw)
    return out


def cube_case(N,p,first,codes,raw):
    D=300000
    W=2
    target=p[N:0:-1]
    off=target.copy()
    other=partners(p[:N+1],W,N)
    R=int((p[:N]&target).sum())
    cubes=[]
    for n in np.flatnonzero(target&~p[:N]).tolist():
        if n<=D:
            continue
        off[n]=False
        cube=find_cube(n,N,D,W,other,first,off)
        off[n]=True
        if cube:
            cubes.append(cube)
            if len(cubes)==R:
                break
    result=audit(N,D,W,[],cubes,p,first)
    f=p[:N].astype(np.int8)
    for cube in cubes:
        for n,s in cube:
            f[n]-=s
    val=int(np.sum(f*target,dtype=np.int64))
    assert val==0
    good=(codes>=1)&(codes<=4)
    good &= good[::-1].copy()
    same=(codes%2)==(codes[::-1]%2)
    assert raw==ratio((good&same).sum(),good.sum())
    def mass(y):
        return ratio(y[good&same].sum(),y[good].sum())
    u=1-f[1:]
    return dict(D=D,audit=result,signed_pair=val,raw=raw,
                one_complement=mass(u),both_complements=mass(u*u[::-1]))


if __name__=='__main__':
    ns=[100000,400024,1000000,1048576,1201200,2000000,3003000,4194304,5000020,
        8000000,10000000,12000000]
    n=max(ns)
    p,omega=factor_tables(n)
    first=factor_data(n,p)
    print(json.dumps([inspect(s,p,omega,first) for s in ns],indent=2))
