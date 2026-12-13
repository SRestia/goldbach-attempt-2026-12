"""Run D:/anaconda/python.exe -B scan.py in P2W08. No local imports."""
import os
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[key]='1'
import csv
from math import comb,isqrt,prod
from fractions import Fraction as F
from itertools import combinations
from random import Random
import numpy as np

R,rho,S=F(13,10),F(29,20),10**130
targets=[2**14,10**6]+[2**a+2*j for a in range(17,22) for j in range(16)]
top=max(targets)
spf=np.arange(top+1,dtype=np.int32)
for p in range(isqrt(top),1,-1):
    spf[p*p::p]=p
pr=np.nonzero(spf==np.arange(top+1))[0][2:]
def sample(n):
    ok=np.ones(n,bool)
    ok[0:2]=False
    ok[-1]=False
    s=n
    while s>1:
        p=int(spf[s]);ok[::p]=False
        while s%p==0:s//=p
    m=np.flatnonzero(ok)
    assert np.all(m[::-1]+m==n)
    P=[int(p) for p in pr[:pr.searchsorted(isqrt(n)+1)] if n%p]
    z=np.zeros(n,np.int8)
    fac=np.ones((6,n),np.int32)
    for p in P:
        ix=np.arange(p,n,p)
        fac[z[ix],ix]=p
        z[ix]+=1
    x=z[m]; y=x[::-1];size=int(x.max())+1
    def table(w):
        assert w.max()<=4
        return np.bincount(x*size+y,weights=w,minlength=size**2).astype(np.int64).reshape(size,size)
    H=table(np.ones_like(x))
    def fix(K):
        diff=H.sum(1)-K.sum(1)
        K[1,:]+=diff;K[:,1]+=diff;K[1,1]-=diff.sum()
        assert np.array_equal(K,K.T) and np.array_equal(K.sum(1),H.sum(1))
        return K
    def thinning(pairfree):
        rng=Random(n)
        K=H.copy()
        K[0,0]=0 if pairfree else 8*sum(rng.randrange(4)==0 for _ in range(H[0,0]//2))
        for j in range(1,size):
            K[0,j]=K[j,0]=2*sum(rng.getrandbits(1) for _ in range(H[0,j]))
        return fix(K)
    b=np.array([1,-2,1]+[0]*(size-3))
    strong=H-H[0,0]*np.outer(b,b)
    assert ((strong-H)@np.arange(size)==0).all() and ((strong-H).sum(1)==0).all()
    # Completely multiplicative colour. Orient every prime-prime orbit.
    primes=pr[pr<n]
    chi=np.ones(n,np.int8)
    chi[primes]=np.random.default_rng(n).choice([-1,1],len(primes))
    q=n-primes
    small=primes[(primes<q)&(q>=2)&(spf[q]==q)]
    chi[n-small]=-chi[small]
    if spf[n//2]==n//2:chi[n//2]=-1
    a=m.copy()
    col=np.ones_like(x);mu=col.copy()
    while a.max()>1:
        f=spf[a]
        a//=f
        col*=chi[f]
        mu*=np.where(f==1,1,np.where(a%f==0,0,-1)).astype(np.int8)
    c=1+col
    nu=mu*mu-c*(mu*mu-mu)
    w=1+(mu-nu)//2
    assert np.array_equal(w[x==0],c[x==0])
    models=dict(true=H,ban=thinning(True),half=thinning(False),strong=strong,
                nu=fix(table(w*w[::-1])),color=fix(table(c*c[::-1])))
    assert all(models[k][0,0]==0 for k in ('ban','strong','nu','color'))
    if n==10**6:
        b=np.array([0,1,-1]+[0]*(size-3))
        models['reverse']=H+25000*np.outer(b,b)
    # All ordered hits with de>n occurring in c_27. d,e use disjoint primes.
    big=np.zeros((3,8),np.int64)
    for i in range(1,size):
        for j in range(2,size):
            t=m[(x==i)&(y==j)]
            if not len(t):continue
            A,B=fac[:i,t].astype(np.int64),fac[:j,n-t].astype(np.int64)
            def products(a,k):
                return [prod(a[h] for h in ix) for ix in combinations(range(len(a)),k)]
            for l in range(2,j+1):
                E=products(B,l)
                for k in range(1,min(i,2)+1):
                    for d in products(A,k):
                        for e in E:big[k,l]+=np.count_nonzero(d*e>n)
    big[2,1]=big[1,2]
    return P,models,big

def scan(n,P,models,big):
    H=models['true']
    M=H.sum(1).tolist();N=sum(M)
    def Pval(t):return prod(1+F(t)/p for p in P)
    P1,P2=Pval(-1),Pval(-2)
    g=F(M[0],N)/P1
    a=sum(F(1,p) for p in P)
    q=sum(F(1,p-1) for p in P)
    mean=F(sum(i*x for i,x in enumerate(M)),N)
    def absval(K):
        return sum(abs(x)*(1+rho)**(i+j) for i,row in enumerate(K.tolist()) for j,x in enumerate(row))/N
    tail=max(map(absval,models.values()))/Pval(-2*rho)+(sum(x*(1+rho)**i for i,x in enumerate(M))/N/Pval(-rho))**2
    D=0
    while tail>=F(1,10000):
        tail*=R/rho;D+=1
    # For degrees <D, total grid error summed over h_l is <= D*len(P)/P1 in grid units.
    h=[S]+[0]*(D-1)
    for p in P:
        for i in range(1,D):h[i]+=h[i-1]//p
    C=[[comb(t,i)*h[t] for i in range(t+1)] for t in range(D)]
    B=np.array([[comb(i,j)*(-1)**j for j in range(len(M))] for i in range(len(M))],np.int64)
    def mom(K):
        return [(i,l,x) for i,row in enumerate((B.T@K@B).tolist()) for l,x in enumerate(row) if x]
    def cell(j,k,ent):
        return sum(w*C[j+k-i-l][j-i] for i,l,w in ent if i<=j and l<=k)
    base=mom(H)
    f=[cell(j,0,base) for j in range(D)]
    scales=[R**d/(N*S)**2 for d in range(D)]
    # Absolute errors after scaling, for the joint, marginals, and their product.
    err=F(D*len(P),N*S)/P1
    norm=max(sum(abs(w) for _,_,w in mom(K)) for K in models.values())
    ef=err*norm
    assert R**D*(ef*2**D+ef*(2*max(map(abs,f))/F(N*S)+ef))<F(1,10**16)
    large=-cell(2,7,mom_from_counts(big))*N*S*scales[9]
    yield 'roots',dict(n=n,H=N,**{'r%d%d'%(i,l):int(big[i,l]) for i in (1,2) for l in range(1,8)},large=float(large))
    for name,K in models.items():
        ent=mom(K)
        best=[F(0)]*2;peak=['',''];first=['','']
        total=0
        for d in range(2,D):
            vals=[cell(j,d-j,ent)*N*S-f[j]*f[d-j] for j in range(1,d//2+1)]
            if d>=4:
                total+=2*sum(map(abs,vals[1:]))-(abs(vals[-1]) if d%2==0 else 0)
            if d==9:c27=-vals[1]*scales[d]
            for t in range(min(2,d//2)):
                v=max(map(abs,vals[t:]))
                pos=next(i+1 for i in range(t,len(vals)) if abs(vals[i])==v)
                val=v*scales[d]
                if val>best[t]:
                    best[t]=val;peak[t]=f'{pos}-{d-pos}'
                if not first[t] and val>F(1,20):
                    first[t]=' '.join(f'{j}-{d-j}' for j,x in enumerate(vals,1) if j>t and abs(x)*scales[d]>F(1,20))
                assert abs(val-F(1,20))>F(1,10**15)
        assert min(best)>tail
        l1=F(total,(N*S)**2)
        assert tail/R**D+F(1,10**16)/(R-1)**2<F(1,10**13)
        assert abs(l1-F(2,5))>F(1,10**12)
        T=F(sum(i*x for i,x in enumerate(K[:,0].tolist())),N)/P1-g*(q+mean-a)
        c11=F(sum(i*j*x for i,row in enumerate(K.tolist()) for j,x in enumerate(row)),N)-mean**2+sum(F(1,p*p) for p in P)
        edge=2*T+c11
        yield 'stats',dict(n=n,model=name,H=N,G_count=int(K[0,0]),minentry=int(K.min()),D=D,g=float(g),
            full=float(best[0]),peak=peak[0],first=first[0],inner=float(best[1]),ipos=peak[1],ifirst=first[1],
            c27scaled=float(c27),T=float(T),c11=float(c11),edge=float(edge),
            signedInner=float(F(int(K[0,0]),N)/P2-g*g+edge),l1=float(l1))

def mom_from_counts(big):
    return [(i,j,(-1)**(i+j)*x) for i,row in enumerate(big.tolist()) for j,x in enumerate(row) if x]

if __name__=='__main__':
    with open('stats.csv','w',newline='') as a,open('roots.csv','w',newline='') as b:
        writers={}
        for n in targets:
            for dst,row in scan(n,*sample(n)):
                if dst not in writers:
                    writers[dst]=csv.DictWriter(a if dst=='stats' else b,fieldnames=row)
                    writers[dst].writeheader()
                writers[dst].writerow(row)
            a.flush();b.flush()
            print(n,flush=True)
