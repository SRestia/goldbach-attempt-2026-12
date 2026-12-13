"""Standalone proof checker. Run without -O. No dependency on search or project."""
import os
for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
from functools import lru_cache
from math import isqrt
from collections import Counter,defaultdict
from itertools import combinations
import numpy as np
from scipy import sparse,linalg
from flint import arb,ctx
ctx.prec=150
ctx.threads=1
if not __debug__: raise RuntimeError('Assertions required')
N=2**24
L=arb(N).log()
F=2**60
U=2**48
M=2**42
def cutpoints():
    assert 27 < (L**(arb(4)/5)*35/100).exp() < 28
    for num,den,k in [(235,1000,49),(26,100,75),(33,100,242),
                      (43,100,1278),(49,100,3468),(495,1000,3769)]:
        assert k**den<N**num<(k+1)**den
    # For odd primes > 10000 the sum of 1/(p-1)^2 <= 1/9999
    s=arb(2)
    for p in range(3,10001,2):
        if all(p%d for d in range(3,isqrt(p)+1,2)):
            s*=1-arb(1)/(p-1)**2
    assert s < arb(13204)/10000 and s*(1-arb(1)/9999)>arb(13200)/10000
    print('finite Euler product',s)

@lru_cache(None)
def log(n):
    return arb(n).log()
@lru_cache(None)
def window(n,a,b):
    if n**100<=N**a:return arb(1)
    if n**100>=N**b:return arb(0)
    t=(b-100*log(n)/L)/(b-a)
    assert 0<t<1
    return 1/(1+(1/t-1/(1-t)).exp())

def factor(n):
    out=[]
    assert n%2==1
    for d in range(3,isqrt(n)+1,2):
        if d*d>n:break
        if n%d==0:
            n//=d
            assert n%d
            out.append(d)
    if n>1:out.append(n)
    assert len(out) in (2,3) and min(out)>=29
    return out

def divisor_bins(fac):
    vals=Counter()
    ds=[]
    for k in range(len(fac)+1):
        for part in combinations(fac,k):
            d=1
            for p in part:d*=p
            s=(-1)**k
            i=((d**64).bit_length()-1)//24
            vals[i]+=s
            ds.append((d,s))
    assert sum(vals.values())==0 and vals[0]==1
    return ds,[(i,v) for i,v in vals.items() if i and v]

def fixed(a):
    b=a*F
    v=int(b.mid().floor().unique_fmpz())
    assert abs(b-v)<2 and abs(v)<=F
    return v

def reconstruct():
    sol=np.loadtxt('solution.csv',dtype=np.int64,delimiter=',')
    rel=np.loadtxt('relations.csv',dtype=np.int64,delimiter=',')
    n=len(sol)
    assert n==52676 and sol.shape==(n,2)
    assert rel.shape==(1922,7) and rel.min()>=-10000 and rel.max()<=10000
    zz=sol[:,1].tolist()
    assert max(map(abs,zz))*1000<=951*U
    iB=[];jB=[];vB=[]
    data=defaultdict(list)
    keymap={key:i for i,key in enumerate(rel[:,0].tolist())}
    assert len(keymap)==len(rel)
    classes=Counter()
    gain=arb(0); square=arb(0); raw=arb(0)
    prev=1
    for j,(m,z) in enumerate(sol.tolist()):
        assert prev<m<N//2
        prev=m
        r=N-m
        f=factor(m);g=factor(r)
        classes[len(f),len(g)]+=1
        assert (len(f)==2 and f[0]>75) or (len(f)==3 and f[0]<=47 and f[1]>75)
        assert f[0]*f[1]>3769
        left,bi=divisor_bins(f)
        right,bj=divisor_bins(g)
        for i,x in bi:
            for k,y in bj:
                iB.append(keymap[65*i+k]);jB.append(j);vB.append(x*y)
        D=-sum(s*log(r//d)*window(d,43,49) for d,s in right if d<=3468)
        c0=fixed(D/128)
        c1=fixed(D*(log(m)-15)/128)
        for d,s in left:
            if d<=3769:data[d].append((j,c0,c1))
        band=sum((log(p) for p in f if 242<p<=1278),arb(0))
        t=band*D
        if len(f)==3:t*=window(f[0],19,26)
        else:t=arb(0)
        gain+=t*z/U
        square+=t*t
        raw+=abs(t)
    assert len(data)==197 and 1 in data
    B=sparse.csr_matrix((np.array(vB,dtype=np.int64),(iB,jB)),(1922,n))
    assert max(abs(B.data))<=6
    drop=[keymap[k] for k in (3041,841,2986,972,3961,3962)]
    R=rel[:,1:].T
    assert np.array_equal(R[:,drop],20*np.eye(6,dtype=np.int64))
    assert not (R@B).any()
    B=B[[i for i in range(1922) if i not in drop]]
    # Exact integer dot products with the dyadic seed.
    res=[]
    for i in range(B.shape[0]):
        lo,hi=B.indptr[i:i+2]
        res.append(abs(sum(int(B.data[k])*zz[B.indices[k]] for k in range(lo,hi)))*F)
    ii=[];jj=[];vv=[]
    for i,d in enumerate(sorted(data)):
        for h in (0,1):
            a=0
            for col,x,y in data[d]:
                val=(x,y)[h]
                ii.append(2*i+h);jj.append(col);vv.append(val)
                a+=val*zz[col]
            res.append(abs(a)+2*sum(abs(zz[col]) for col,x,y in data[d]))
    C=sparse.csr_matrix((np.array(vv,dtype=np.int64),(ii,jj)),(394,n))
    # ||Av||_2, including the rounding radius
    err=arb(sum(s*s for s in res)).sqrt()/(F*U)
    print('classes',classes,'B,C',B.shape,C.shape,'d rows',len(data))
    print('seed gain',gain,'l2 target',square.sqrt(),'abs target',raw,'seed residual upper',err,flush=True)
    assert err<arb(2)/10**12 and square<4000**2 and 21708<gain<21709
    return B,C

def gram(B,C):
    # A0 = [B ; C/F] = X/2^20+Y/2^40+Z/2^60, with floor digits.
    mask=2**20-1
    def piece(top,func):
        T=C.copy()
        T.data=func(T.data)
        return sparse.vstack([top,T],format='csr')
    zero=sparse.csr_matrix(B.shape,dtype=np.int64)
    X=piece(B*2**20,lambda v:v>>40)
    Y=piece(zero,lambda v:(v>>20)&mask)
    Z=piece(zero,lambda v:v&mask)
    # int64 safe: n * 36 * 2^40 * 4 < 2^63, plus smaller terms.
    r=(X@X.T).toarray()*4
    H=(X@Y.T).toarray()
    r+=(H+H.T)>>18
    H=(X@Z.T).toarray()
    r+=(H+H.T+(Y@Y.T).toarray())>>38
    assert r.shape==(2310,2310) and r.dtype==np.int64
    assert r.min()>-2**58 and r.max()<2**58
    return r

def certify(r):
    # Numerical inverse is a proposed integer witness only.
    G=r.astype(float)/M
    s=1/np.sqrt(G.diagonal())
    H=G*s[:,None]*s[None,:]
    q0=np.rint((s[:,None]*linalg.cho_solve(linalg.cho_factor(H),np.eye(len(r)))*s[None,:])*M)
    assert np.max(np.abs(q0))<2**60
    q=q0.astype(np.int64)
    assert np.max(np.abs(q))<2**60
    norm=max(sum(map(abs,row)) for row in q.tolist())
    assert norm<5000000*M
    # Signed int64 arithmetic. Dot products on 20-bit digits are < 2310*2^40.
    def digits(a):
        return [np.ascontiguousarray(((abs(a)>>(20*i))&(2**20-1))*np.sign(a))
                for i in range(3)]
    acc=np.zeros_like(q)
    x=digits(q);y=digits(r.T)
    for i in range(3):
        for j in range(3):
            p=x[i]@y[j].T
            assert p.dtype==np.int64
            shift=20*(i+j)-62
            acc+=p<<shift if shift>=0 else p>>(-shift)
    acc[np.diag_indices_from(acc)]-=2**22
    assert acc.min()>-2**50 and acc.max()<2**50  # safe absolute row sums
    b=int(np.max(abs(acc).sum(axis=1)))+9*2310
    print('Q infinity norm upper',norm/M,'dyadic defect upper',b/2**22,flush=True)
    # ||QG-I||inf <= b/2^22 + 5e6*2310*2^-38
    assert b*2**16+5000000*2310<2**37
    assert (21708*10-4)*2*10000*10**7 > 19598*10*13204*N
    assert (21709*10+4)*2*10000*10**7 < 19606*10*13200*N
    print('PASS: exact projection exists, ||h-v||2 < 1e-8, 0.0019598 < gain < 0.0019606')

if __name__=='__main__':
    cutpoints()
    certify(gram(*reconstruct()))
