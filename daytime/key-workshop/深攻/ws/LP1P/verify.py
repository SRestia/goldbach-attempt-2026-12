"""Standalone primal certificate check. Run with python -B verify.py, no -O.
Only the integer B proposal uses floating point. All verdicts use integers or Arb.
"""
import json
from collections import Counter,defaultdict
from functools import lru_cache
from math import isqrt,prod
from itertools import combinations
import numpy as np
from scipy.sparse import coo_matrix
from flint import arb,ctx,fmpz_mat

if not __debug__: raise RuntimeError('assertions required')
ctx.prec=144
ctx.threads=1
N=2**24
L=arb(N).log()
F=2**22
def prime(p):
    return p>1 and all(p%d for d in range(2,isqrt(p)+1))
primes=[p for p in range(2,4097) if prime(p)]
def factors(n):
    a=[]
    for p in primes:
        if p*p>n: break
        if n%p==0:
            n//=p
            assert n%p
            a.append(p)
    if n>1: a.append(n)
    return a
def bins(a):
    # Include divisor 1 and both endpoints.
    r=Counter()
    for k in range(len(a)+1):
        for t in combinations(a,k):
            i=(prod(t)**64).bit_length()-1
            r[i//24]+=(-1)**k
    assert sum(r.values())==0 and r[0]==1 and r[64]==0
    return {i:z for i,z in r.items() if z}
@lru_cache(None)
def log(n):return arb(n).log()
@lru_cache(None)
def psi(p):
    if p>=76:return arb(0)
    t=(26-100*log(p)/L)/7
    assert 0<t<1
    a=(-1/t).exp()
    return a/(a+(-1/(1-t)).exp())
def check_inverse(gram):
    n=len(gram)
    # A coarse integer approximate inverse is sufficient.
    scale=2**30
    B=np.rint(np.linalg.inv(gram.astype(float)/(F*F))*scale).astype(np.int64)
    bnorm=max(sum(abs(x) for x in row) for row in B.tolist())
    assert bnorm<6000*scale
    def integer_matrix(x):return fmpz_mat(n,n,x.ravel().tolist())
    g=integer_matrix(gram)
    b=integer_matrix(B)
    gb=g*b
    t=scale*F*F
    enorm=max(sum(abs(int(gb[i,j])-(t if i==j else 0)) for j in range(n)) for i in range(n))
    print("integer inverse check",bnorm,scale,enorm,t,flush=True)
    assert enorm*4<t
    # ||G^-1||_inf < 8000. Hence sigma_min(A0)>1/90.
    assert 90**2>8000

def run():
    z=(arb(35)/100*L.root(5)**4).exp()
    assert 27<z<28
    for a,b,d in [(19,100,23),(47,200,49),(26,100,75),(33,100,242),
                  (43,100,1278),(49,100,3468),(99,200,3769)]:
        assert d**b < N**a < (d+1)**b
    with open('certificate.json',encoding='ascii') as f:
        cert=json.load(f)
    V=cert['points']
    den=cert['den']
    assert den==10**14 and len(V)==29794 and len({m for m,h in V})==len(V)
    R=defaultdict(dict)
    rowres=defaultdict(arb)
    dep={tuple(k):[(tuple(t),c) for t,c in lst] for k,lst in cert['relations']}
    assert len(dep)==118
    c0=arb(0)
    c1=arb(0)
    total=arb(0)
    diagnostic=Counter()
    for j,(m,H) in enumerate(V):
        assert type(m)==type(H)==int and m%2 and 1500000<m<N//2 and 100*abs(H)<=99*den
        r=N-m
        a=factors(m)
        b=factors(r)
        assert len(a) in (2,3) and len(b)==2 and a[0]>=29 and 101<=b[0]<=1278 and b[1]>3468
        assert a[0]*a[1]>3769
        assert prod(a)==m and prod(b)==r
        diagnostic[len(a)]+=1
        for i,s in bins(a).items():
            for k,t in bins(b).items():
                if i and k:R[i,k][j]=s*t
        h=arb(H)/den
        U=log(b[0])
        lm=log(m)
        u=U/8
        v=u*(lm-15)
        for p in [1]+a:
            if p<=3769:
                rowres[p,-1]+=h*u
                rowres[p,-2]+=h*v
        # Band and full sum directly over prime factors, with D0 = -log u.
        cost=arb(0)
        full=arb(0)
        for p in a:
            q=1-sum(psi(t) for t in a if t!=p)
            if p>=50: full+=q*log(p)*U
            if 243<=p<=1278:cost+=q*log(p)*U
        c0+=cost*h
        c1+=abs(cost)
        total+=full*h
    print("types",diagnostic,"unscaled band",c0,"l1",c1,"full",total,flush=True)
    assert arb('31403.69')<c0<arb('31403.70') and c1<426077 and abs(total)<arb(1)/10**10
    assert len(R)==1083 and len(rowres)==396
    # For each removed joint row, prove 12 R_i = sum a_ij R_j over Z.
    for k,lst in dep.items():
        v=Counter({j:12*z for j,z in R[k].items()})
        for t,w in lst:
            assert t in R and t not in dep and type(w)==int
            for j,z in R[t].items():v[j]-=w*z
        assert not any(v.values())
    rows=[];cols=[];vals=[]
    def add(i,j,z):
        assert abs(z)<=3*F
        rows.append(i);cols.append(j);vals.append(z)
    res=arb(0)
    n=0
    for k,row in sorted(R.items()):
        if k in dep:continue
        s=sum(z*V[j][1] for j,z in row.items())
        res+=(arb(s)/den)**2
        for j,z in row.items():add(n,j,F*z)
        n+=1
    assert n==965
    mid={k:n+i for i,k in enumerate(sorted(rowres))}
    for v in rowres.values():res+=v**2
    print('residual norm',res.sqrt(),flush=True)
    assert res<arb(9)/10**24
    for j,(m,_) in enumerate(V):
        u=log(factors(N-m)[0])/8
        for k,x in [(-1,u),(-2,u*(log(m)-15))]:
            z=int((F*x).floor().unique_fmpz())
            assert abs(x-arb(z)/F)<arb(1)/F
            for p in [1]+factors(m):
                if p<=3769:add(mid[p,k],j,z)
    n+=len(mid)
    assert n==1361 and len(V)*(3*F)**2<2**63
    A=coo_matrix((np.array(vals,np.int64),(rows,cols)),shape=(n,len(V))).tocsr()
    assert A.nnz==len(vals) and A.dtype==np.int64
    gram=(A@A.T).toarray()
    assert gram.dtype==np.int64
    print('matrix',A.shape,A.nnz,'max diagonal',max(gram.diagonal()),flush=True)
    check_inverse(gram)
    assert 8*len(V)*1000**2<F**2 and 1000-90>90*10
    # ||A-A0||_2 < .001, 1/90-.001>1/100.
    # ||h-h0||_2 < 3e-10, hence objective loss < .001.
    S=arb(2)
    for p in primes[1:]:
        S*=1-arb(1)/(p-1)**2
    tail=S*4095/4096
    assert S<arb('1.32036') and tail>arb('1.32003')
    lower=(c0-3*c1/10**10)*2/(N*S)
    upper=(c0+3*c1/10**10)*2/(N*tail)
    print("S upper partial product",S,"normalized bounds",lower,upper)
    assert arb('0.002835')<lower<upper<arb('0.002837')
    print('PASS: exact feasible movement in (0.002835,0.002837)')
if __name__=='__main__':run()
