"""I15–21 的有限恒等式抽验，只核正负号、归一化、指标。"""
from itertools import product
from collections import Counter
from math import gcd
import numpy as np
rng=np.random.default_rng(121321)
counts=Counter()

def ck(name,a,b):
    assert np.allclose(a,b,atol=4e-9,rtol=2e-9), (name,np.max(np.abs(a-b)))
    counts[name]+=1

def e(x,p):
    return np.exp(2j*np.pi*(np.asarray(x)%p)/p)

def units(d):
    return np.array([a for a in range(d) if gcd(a,d)==1],dtype=int)

def inv(x,d):
    return pow(int(x),-1,d)

def inverses(x,d):
    return np.array([inv(a,d) if gcd(a,d)==1 else 0 for a in x])

def Smat(d):
    u=units(d)
    y=np.arange(d)
    return e(np.outer(y,u),d)@e(np.outer(inverses(u,d),y),d)

def dual_moment(g,k,expon):
    p=len(g)
    xn=np.arange(p)
    tot=0
    for b in product(range(p),repeat=k):
        z=1
        for i,t in enumerate(b):
            v=g[(xn+t)%p]
            z=z*(np.conj(v) if i%2 else v)
        ss=np.sum(z)
        tot+=int(round(float(ss.real**2+ss.imag**2)))**(expon//2)
    return tot

for p in [3,5]:
    g=rng.integers(-2,3,p)+1j*rng.integers(-1,2,p)
    for R,s in [(4,1),(6,1),(6,2)]:
        assert dual_moment(g,R,2*s)==dual_moment(g,2*s,R)
        counts["I69 integral dual moment"]+=1

for sel in product([2,3],repeat=4):
    a=np.zeros((4,4),dtype=int)
    for i,k in enumerate(sel):
        for j in range(k):
            a[i,(i+j)%4]=1
    d=abs(round(np.linalg.det(a)))
    assert d in {0:[0],1:[1],2:[1,2],3:[2],4:[3]}[sel.count(3)]
    counts["I18 cyclic determinant"]+=1

for p in [3,5,7,11,13,17]:
    xx=np.arange(p)
    iv=inverses(xx,p)
    F=e(np.outer(xx,xx),p)/np.sqrt(p)
    R=np.eye(p)[iv]
    S=Smat(p)
    K=S[1]/np.sqrt(p)
    cs=sorted({1,int(rng.integers(1,p))})
    for c in cs:
        Rc=np.eye(p)[(c*iv)%p]
        U=F@R@F@Rc
        U0=S[1:,1:][:,(c*iv[1:])%p-1]/p+1/p
        ck("I17 U",U[1:,1:],U0)
        ck("I17 U norm",U0@U0.conj().T,np.eye(p-1))
        ck("I17 U fixes 0",U[:,0],np.eye(p)[0])
        ck("I17 U fixes 1",U0.sum(axis=1),np.ones(p-1))
        if p<=11 and c==1:
            w=[np.diag(e(xx[1:]*a,p))@U0 for a in xx]
            wv=[u@np.diag(e(xx[1:]*b,p))@U0.conj().T for u in w for b in xx]
            avg=np.mean(np.abs(np.einsum("ijt,ktj->ik",np.array(wv),np.array(wv)))**2)
            D=np.abs(U0)**2
            ck("I77 complete average",avg,np.trace(np.linalg.matrix_power(D@D.T,2)))
        for s in range(1,p):
            Ps=R@F.conj().T@np.diag(e(s*xx,p))@F@R
            for x in xx:
                if x==0 or (1+s*x)%p==0:
                    continue
                assert np.argmax(np.abs(Ps[:,x]))==(x*inv(1+s*x,p))%p
                counts["I84 Mobius"]+=1
            drop=U0-1/p
            A=drop.conj().T@np.diag(e(s*xx[1:],p))@drop
            w=c*inv(s,p)%p
            B=e(-w*(iv[1:,None]+iv[None,1:]),p)*K[(w*w*np.outer(iv[1:],iv[1:]))%p]/np.sqrt(p)
            ck("I85 deleted terms",B-A,np.full_like(A,1/p+1/p**2))
            for t in rng.integers(1,p,2):
                Lt=F@np.diag(e(c*t*iv,p))@F.conj().T
                ck("I84 L",Lt,K[(c*t*(xx[:,None]-xx[None,:]))%p]/np.sqrt(p)+1/p)
                W=R@F.conj().T
                X=np.diag(e(s*xx,p))@U@np.diag(e(t*xx,p))@U.conj().T
                ck("I84 conjugation",W@X@W.conj().T,Ps@Lt)

            if p<=7 and c==1:
                ss=[s,1,2]
                tt=rng.integers(1,p,3)
                Z=np.eye(p,dtype=complex)
                for a,t in zip(ss,tt):
                    L=K[(t*(xx[:,None]-xx[None,:]))%p]/np.sqrt(p)
                    P=np.zeros_like(L)
                    for x in xx:
                        if (1-a*x)%p:
                            P[x,x*inv(1-a*x,p)%p]=1
                    Z=Z@P@L
                total=0
                for x in product(xx,repeat=3):
                    if any((1-ss[i]*x[i])%p==0 for i in range(3)):
                        continue
                    g=[x[i]*inv(1-ss[i]*x[i],p)-x[(i+1)%3] for i in range(3)]
                    total+=np.prod(K[(tt*np.array(g))%p])
                ck("I86 cyclic expansion",np.trace(Z),total/p**1.5)

for fac in [(3,5),(5,7),(3,25),(5,11),(3,5,7)]:
    d=int(np.prod(fac))
    u=units(d)
    S=Smat(d)
    loc={l:Smat(l) for l in fac}
    for _ in range(250):
        h,k,x,y,A=map(int,[rng.integers(-d,d),rng.integers(-d,d),rng.choice(u),rng.choice(u),rng.choice(u)])
        q=A*inv(x*y,d)
        total=1
        for l in fac:
            c=inv(d//l,l)
            total*=loc[l][h%l,(k*q*c*c)%l]
        ck("I91 CRT",S[h%d,k*q%d],total)
    a=rng.normal(size=d)+1j*rng.normal(size=d)
    b=rng.normal(size=d)+1j*rng.normal(size=d)
    proj=np.outer(S[:,0],S[:,0])/len(u)
    Af=np.fft.fft(a)
    Bf=np.fft.fft(b)
    for A in u:
        lhs=sum(a[x]*b[A*inv(x,d)%d] for x in u)-sum(a[u])*sum(b[u])/len(u)
        rhs=Af@(S[:,A*np.arange(d)%d]-proj)@Bf/d**2
        ck("I91 Fourier inversion",lhs,rhs)

for p in [5,7,11]:
    u=units(p)
    U=Smat(p)[1:,inverses(u,p)]/p+1/p
    V=np.kron(U,U.conj())
    diff=(u[:,None]-u[None,:]).flatten()%p
    for _ in range(6):
        I=(np.arange(p)-int(rng.integers(p)))%p < int(rng.integers(1,p))
        J=(np.arange(p)-int(rng.integers(p)))%p < int(rng.integers(1,p))
        iv=np.where(I[diff])[0]
        jv=np.where(J[diff])[0]
        C=V[np.ix_(iv,jv)]
        X=C@C.conj().T
        W=np.array([np.diag(e(a*u,p))@U@np.diag(e(b*u,p))@U.conj().T for a,b in product(range(p),repeat=2)])
        wt=np.outer(np.fft.fft(I)/p,np.fft.fft(J)/p).flatten()
        G=np.einsum("ijt,ktj->ik",W,W)
        ck("I93 Ad mixed trace",np.trace(X@X),wt@(np.abs(G)**2)@wt)

for label,n in sorted(counts.items()):
    print(label,n)
print("finite identity tests passed",sum(counts.values()))
