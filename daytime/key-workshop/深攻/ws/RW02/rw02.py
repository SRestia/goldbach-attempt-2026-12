"""RW02. Run with D:/anaconda/python.exe -B rw02.py. Outputs to stdout only."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
from math import log, sqrt, pi, atan, isqrt, gcd, exp
import numpy as np
from fractions import Fraction as Fr
from collections import Counter
from itertools import product
import networkx as nx

def window(n):
    w=int(n/(2*log(n)))
    W=2*w+1
    Q=round(W**(1/3))
    while Q**3>W: Q-=1
    while (Q+1)**3<=W: Q+=1
    return n//2-w,W,Q

def invgram(n,lo,W,Q):
    def crt(d,e):
        g=gcd(d,e)
        if n%g: return 0
        r=d*((n//g)*pow(d//g,-1,e//g)%(e//g))
        t=d*e//g
        return (lo+W-1-r)//t-(lo-1-r)//t
    U=np.empty((Q,Q)); V=U.copy()
    for i,j in product(range(Q),repeat=2):
        d,e=i+1,j+1
        k=d*e//gcd(d,e)
        U[i,j]=(lo+W-1)//k-(lo-1)//k
        V[i,j]=crt(d,e)
    return tuple(np.linalg.pinv(U+s*V,rcond=1e-12,hermitian=True) for s in [1,-1])

def polys(n,lo,om,Q,C2,inv):
    # C2 is twice the endpoint weight. Histograms and the reflected product use int64.
    W=len(om)
    K=int(om.max())+1
    H=np.bincount(om+om[::-1],weights=C2*C2[::-1],minlength=2*K-1)
    U=np.array([np.bincount(om[(-lo)%d::d],weights=C2[(-lo)%d::d],minlength=K)
                for d in range(1,Q+1)])
    V=np.array([np.bincount(om[::-1][(-lo)%d::d],weights=C2[::-1][(-lo)%d::d],minlength=K)
                for d in range(1,Q+1)])
    assert H[0]==sum(int(x) for x in (C2*C2[::-1])[(om==0)&(om[::-1]==0)])
    A=U+V; B=U-V
    F=(A.T@inv[0]@A-B.T@inv[1]@B)/2
    F=np.bincount(np.add.outer(np.arange(K),np.arange(K)).ravel(),weights=F.ravel())
    energy=np.bincount(om,weights=C2*C2)@(.25**np.arange(K))/(4*W)
    return (H-F)/(4*W), F[0]/(4*W),energy, int(H[0])//4,U,V

def points(k):
    x,w=np.polynomial.legendre.leggauss(k)
    r=.125
    c=(1-r)/sqrt(r)
    h=2*atan(c/2)/pi
    u=(1+x)/2
    y=c/np.tan(h*pi/2*(1-u*u))
    s=(2/(y+np.sqrt(y*y-4)))**2
    return (r+s)/(2*(1+r*s)), w*u,h

def score(n,P):
    Y,F0,E,N,_,_=P
    norms=[]
    for k in (96,192):
        z,w,h=points(k)
        norms.append(sqrt(w@(np.polynomial.polynomial.polyval(z,Y)**2)))
    assert abs(norms[0]-norms[1])<1e-12
    return (log(n)**3*norms[-1],E**(1-h)*norms[-1]**h/F0,N)

def sieve(n,lo,W):
    b=isqrt(n)+1
    A=np.ones(10*b,dtype=bool); A[:2]=False
    for p in range(2,isqrt(len(A))+1):
        if A[p]: A[p*p::p]=False
    v=np.arange(lo,lo+W,dtype=np.int64)
    om=np.zeros(W,dtype=np.int16)
    fac=np.zeros(W,dtype=np.int32)
    for p in np.flatnonzero(A[:b]):
        p=int(p)
        k=p
        while k<lo+W:
            i=slice((-lo)%k,None,k)
            om[i]+=1
            v[i]//=p
            k*=p
        if p**5>n**2 and p*p<lo:
            fac[(-lo)%p::p]=p
    om+=(v>1)
    fac[(om!=2)|(v==1)]=0
    assert A[v[fac>0]].all()
    return om-1,fac

def cycle_test(n,lo,fac):
    # x=ab, x'=n-x=cd, all factors exceed n^.4. Retain pairs where both are in the graph.
    W=len(fac); g=nx.Graph()
    valid=np.flatnonzero((fac>0)&(fac[::-1]>0))
    for i in valid:
        p=int(fac[i]);q=int((lo+i)//p)
        assert p*q==lo+i and q*q>lo and p**5>n**2
        g.add_edge(p,q,pos=int(i))
    codes=np.zeros(W,dtype=np.int32)
    k=0
    while True:
        orig=k
        for cycle in nx.cycle_basis(g):
            edges=list(zip(cycle,cycle[1:]+cycle[:1]))
            if not all(g.has_edge(x,y) for x,y in edges):continue
            assert len(edges)%2==0
            k+=1
            for j,(x,y) in enumerate(edges):
                codes[g[x][y]['pos']]=k*(-1)**j
            g.remove_edges_from(edges)
        if k==orig:break
    ix=codes[valid]
    assert k>0
    rng=np.random.default_rng(n+3)
    best=0
    for _ in range(300):
        s=np.r_[0,2*rng.integers(2,size=k)-1]
        a=s[abs(ix)]*np.sign(ix)
        b=int(a@a[::-1])
        if abs(b)>abs(best): best=b;chosen=a
    c=np.zeros(W,dtype=np.int16); c[valid]=chosen
    val=Counter()
    for j in np.flatnonzero(c):
        p=int(fac[j]);q=int((lo+j)//p)
        val[p]+=int(c[j]);val[q]+=int(c[j])
    assert all(x==0 for x in val.values()) and c.sum()==0
    assert (c*c[::-1]).sum()==best!=0
    print('cycles',n,'pairs',len(valid)//2,'cycles',k,'changed',int(abs(c).sum()),'oriented cross',best,
          'joint mass numerator',int(((2+c)*(2+c[::-1])-4).sum()))
    return c

def run(n):
    lo,W,Q=window(n); om,fac=sieve(n,lo,W)
    inv=invgram(n,lo,W,Q)
    rng=np.random.default_rng(n)
    base=np.full(W,2,dtype=np.int16)
    P=polys(n,lo,om,Q,base,inv)
    print('n W Q true (L^3 norm, J_Y, PP)',n,W,Q,score(n,P))
    def changed(c,description):
        P2=polys(n,lo,om,Q,base+c,inv)
        assert np.array_equal(P[4],P2[4]) and np.array_equal(P[5],P2[5])
        D=P2[0]-P[0]; b=int((c*c[::-1]).sum())
        D[2]-=b/(4*W)
        assert abs(D).max()<1e-14 and P[3]==P2[3]
        print(description,b,'/ (4W)',score(n,P2))
    j=np.arange((-lo)%3,W,3)
    jj=j[((n-lo-j)%5==0)&(om[j]==1)&(om[W-1-j]==1)]
    jj=jj[:len(jj)//2*2]
    if len(jj):
        for sign in [1,-1]:
            c=np.zeros(W,dtype=np.int16);c[jj]=1-2*(np.arange(len(jj))%2)
            c[W-1-jj]=sign*c[jj]
            changed(c,'3p+5q '+str(len(jj)))
    if n in [77597520,96996900]:
        changed(cycle_test(n,lo,fac),'log')
    if n%4==0:
        j=np.arange((-lo)%2,W//2,2)
        a=j[(om[j]==1)&(om[W-1-j]==1)]
        # v2=1 at the moved sites. The odd cofactors have two prime factors > Q.
        h=j[om[j]==2]
        good=np.zeros(W,bool)
        good[h]=True
        good[W-1-h]=om[W-1-h]==2
        for d in range(3,Q+1):
            good[(-lo)%d::d]=False
        b=h[good[h]&good[W-1-h]]
        K=min(len(a),len(b))
        if K:
            labels=om.copy()
            labels[a[:K]]=2
            labels[b[:K]]=1
            swap=polys(n,lo,labels,Q,base,inv)
            for i in [4,5]:assert np.array_equal(swap[i],P[i])
            diff=swap[0]-P[0]
            diff[2:5]+=2*K/W*np.array([1,-2,1])
            assert abs(diff).max()<1e-14 and swap[2]==P[2] and swap[3]==P[3]
            print('permutation',K,score(n,swap))
    c=base.copy(); j=np.flatnonzero(om==0)
    c[j]=4*rng.integers(2,size=len(j))
    i=np.flatnonzero((om[:W//2]==0)&(om[:W//2:-1]==0))
    c[W-1-i]=4-c[i]
    if om[W//2]==0:c[W//2]=0
    U=polys(n,lo,om,Q,c,inv)
    assert U[3]==0
    print('U',score(n,U))

def exact(n):
    lo,W,Q=window(n)
    # Fraction arithmetic. Independent Mobius-convolution and unweighted CRT check.
    dmax=lo+W-1
    z=Fr(1,4)
    f=[Fr(0)]*(dmax+1); f[1]=Fr(1)
    for d in range(2,dmax+1):
        p=next((i for i in range(2,isqrt(d)+1) if d%i==0),d)
        f[d]=z*f[d//p]
    g=f.copy()
    for d in range(1,dmax+1):
        for x in range(2*d,dmax+1,d):g[x]-=g[d]
    I=range(lo,lo+W)
    v={d:[Fr(int(x%d==0)) for x in I] for d in range(1,dmax+1) if any(x%d==0 for x in I)}
    def dot(a,b):return sum(x*y for x,y in zip(a,b))
    def sub(a,b,c):return [x-c*y for x,y in zip(a,b)]
    def refl(a,b):return dot(a,b[::-1])/W
    def ortho(d):
        basis=[]
        def rem(t):
            for a,aa in basis:t=sub(t,a,dot(t,a)/aa)
            return t
        for k in range(1,d+1):
            for a in [v[k],v[k][::-1]]:
                b=rem(a)
                if any(b):basis.append((b,dot(b,b)))
        return rem
    t=[f[x]/z for x in I]
    D=Q+2
    uq,ud=ortho(Q),ortho(D)
    h=[sum(g[d] for d in v if d>D and x%d==0)/z for x in I]
    assert ud(h)==ud(t)
    def y(a):return refl(a,a)
    assert y(uq(t))-y(uq(h))==y(sub(ud(t),uq(t),1))-y(sub(ud(h),uq(h),1))
    for d,e in product(v,repeat=2):
        k=gcd(d,e)
        if n%k:count=0
        else:
            a=d*((n//k)*pow(d//k,-1,e//k)%(e//k))
            m=d*e//k;count=(lo+W-1-a)//m-(lo-1-a)//m
        assert count==dot(v[d],v[e][::-1])
    return len(v)**2

if __name__=='__main__':
    small=[p for p in range(2,401) if all(p%d for d in range(2,isqrt(p)+1))]
    assert sum(isqrt(10**12//p)+1 for p in small if p>=11)<7100000
    for p in small:
        if p<11:
            assert 1+2.25*sqrt(p)/(p-1)/(1-1/sqrt(p))<12
    print('tail at L=1000',2*(40*1000)**2*exp(-(1000-log(2000))/6+45+20))
    print('integer and rational checks',sum(exact(n) for n in range(80,161,2)))
    for n in [1000042,10750316,11741730,77597520,80077132,96996900]:run(n)

