"""Exact cycle model audits and independent direct check of the arithmetic sums."""
from fractions import Fraction as Q
from math import gcd, log, exp, isqrt, factorial, prod
from collections import Counter
import csv
from itertools import combinations

def partitions(n,a=1):
    if not n: yield ()
    for j in range(a,n+1):
        for t in partitions(n-j,j): yield (j,)+t

def cycle(n):
    H=[[0]*(n+1) for _ in range(2)]
    count=[0,0]
    atoms=0
    size=factorial(n)
    for p in partitions(n):
        atoms+=1
        k=len(p)%2
        w=size//prod(a**b*factorial(b) for a,b in Counter(p).items())
        count[k]+=w
        d=[1]+[0]*n
        for a in p:
            for j in range(n,a-1,-1): d[j]-=d[j-a]
        for j in range(n+1):
            H[k][j]+=w*d[j]
    assert count[0]==count[1]==size//2
    T=[]; U=[]
    for j in range(n+1):
        T.append(Q(H[0][j]+H[1][j],size))
        U.append(Q(H[0][j]-H[1][j],size))
    assert T==[1,-1]+[0]*(n-1) and U==T[::-1]
    g=lambda q:max(n-q,0)**2
    rows=[]
    for b in (-1,0,1):
        O=X=0
        for i in range(n+1):
            for j in range(n+1):
                v=T[i]*T[j]+b*U[i]*U[j]
                w=U[i]*U[j]+b*T[i]*T[j]
                if i<n-1 or j<n-1: assert v==T[i]*T[j]
                O+=v*g(i+j)/2
                X+=w*g(i+j)/2
        assert (O,X)==(1,b)
        rows.append((b,int(O),int(X),1+b))
    print("cycle",n,atoms,rows)

def factor(j):
    f=[]
    p=2
    while p*p<=j:
        if j%p==0:
            f.append(p)
            j//=p
            if j%p==0: return []
        p+=1
    if j>1: f.append(j)
    return f

def step(t):
    if t<=0: return 0
    if t>=1: return 1
    a=exp(-1/t); b=exp(-1/(1-t))
    return a/(a+b)

def direct(row):
    N=int(row["N"])
    L=log(N); z=exp(.35*L**.8)
    S=1.320323631693739
    for p in range(3,isqrt(N)+1,2):
        if N%p==0 and factor(p)==[p]: S*=(p-1)/(p-2)
    vals=[0.]*8
    for m in range(2,N-1):
        r=N-m
        if gcd(m,r)>1: continue
        a,b=factor(m),factor(r)
        if not a or not b or min(a+b)<=z: continue
        h=y=c=0
        for l in range(len(a+b)+1):
            for sub in combinations(a+b,l):
                d=prod(sub)
                x=log(m*r/(d*d))/(2*L)
                q=(-1)**l*x*x/2
                h+=q*step((x+.0006)/.0012)
                y+=q*step((x-.0002)/.0004)
                c+=(-1)**l*step((x+.0006)/.0012)
        sig=(-1)**len(a+b)
        P=log(m)*log(r)/L**2 if len(a+b)==2 else 0
        v=(P,h,h*sig,y*sig,abs(h),c*sig,abs(c),int(P!=0))
        for l in range(len(v)): vals[l]+=v[l]
    err=max(abs(x*(.5 if key=="pp" else L*L/(N*S))-float(row[key]))
            for key,x in zip("G O X Xshort absH Xzero absZ pp".split(),vals))
    print("direct",N,err)
    assert err<1.e-10

for n in (3,5,8,12,20,32): cycle(n)
with open("radial.csv") as fp:
    rows=list(csv.DictReader(fp))
for row in rows:
    if int(row["N"]) in (65536,131072,510510): direct(row)
print("rows:",len(rows))
for key in ("T","T32","G","O","X","Xshort","Xzero","U","iid","absH","raw","err"):
    xs=[float(r[key]) for r in rows]
    print(key,min(xs),max(xs))
print("T32 under .30",sum(float(r['T32'])<.30 for r in rows))
print("Xshort-X max",max(abs(float(r["Xshort"])-float(r["X"])) for r in rows))

def smooth_check(row,S):
    # Independent Dirichlet convolutions on all integers, no log-subset code.
    import numpy as np
    N=int(row["N"])
    L=log(N)
    z=exp(.35*L**.8)
    mu=np.ones(N+1,np.int32)
    logv=np.log(np.arange(N+1,dtype=float).clip(min=1))/L
    prime=np.ones(N+1,bool)
    good=np.ones(N+1,bool)
    mark=np.zeros(N+1)
    lam=np.zeros(N+1)
    for p in range(2,N+1):
        if not prime[p]: continue
        prime[2*p::p]=False
        mu[p::p]*=-1
        mu[p*p::p*p]=0
        if p<=z: good[p::p]=False
        if .10<logv[p]<=.25: mark[p::p]+=logv[p]
        b=p
        while b<=N:
            lam[b]=logv[p]
            b*=p
    good[mu==0]=False
    C=np.zeros(N+1); Z=np.zeros(N+1); D=lam.copy()
    for d in range(1,int(N**.49)+1):
        v=mu[d]*step((.49-logv[d])/.06)
        D[d::d]-=v*logv[1:N//d+1]
        Z[d::d]+=v
        C[d::d]-=mu[d]*step((.26-logv[d])/.07)
    C[1]+=1
    vals=np.zeros(22)
    for b in range(3,N//2,2):
        if not lam[b] or b<=N**.12: continue
        a=np.arange(1,(N//2-1)//b+1,2)
        m=a*b
        r=N-m
        t=C[a]*lam[b]
        x=t*D[r]
        y=t*(D[r]+.5*Z[r])
        ok=good[m]&good[r]
        if b<=N**.235:
            vals[10:14]+=np.array([abs(x).sum(),x.sum(),y.sum(),abs(x.sum())])
            continue
        vals[1:9]+=np.array([x.sum(),abs(x).sum(),y.sum(),abs(y).sum(),
                             x[ok].sum(),abs(x[ok]).sum(),y[ok].sum(),abs(y[ok]).sum()])
        if prime[b]: vals[9]+=abs(x[~ok]).sum()
        sig=mu[m]*mu[r]*ok
        for j,w in [(14,x),(18,y)]:
            u=np.array([(w*sig*mark[m]).sum(),(w*sig).sum()])
            vals[j:j+2]+=u
            if b>N**.73: vals[j+2:j+4]+=u
    err=max(abs(vals[1:]*(2*L*L/(N*S))-np.array(list(map(float,list(row.values())[2:])))))
    print("smooth",N,err)
    assert err<1.e-10

with open("smooth.csv") as fp:
    for row in csv.DictReader(fp):
        if int(row["N"]) in (65536,131072,510510):
            S=1.320323631693739
            if int(row["N"])==510510:
                S*=prod((p-1)/(p-2) for p in (3,5,7,11,13,17))
            smooth_check(row,S)
