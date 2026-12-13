"""Independent K=2 audit. Run with python -B audit.py, no input files."""
import os
os.environ['OMP_NUM_THREADS']='1'
import math as mt
import numpy as np
from collections import defaultdict
from fractions import Fraction

def sieve(n):
    sp=np.arange(n+1,dtype=np.int32)
    for p in range(2,mt.isqrt(n)+1):
        if sp[p]==p:
            v=sp[p*p::p]
            np.minimum(v,p,out=v)
    primes=sp==np.arange(n+1)
    primes[:2]=False
    mu=np.ones(n+1,np.int8)
    li=mu.copy()
    for k in range(1,n.bit_length()):
        i=np.arange(2**k,min(n+1,2**(k+1)),dtype=np.int32)
        p=sp[i]
        j=i//p
        mu[i]=-mu[j]*(j%p!=0)
        li[i]=-li[j]
    lam=np.zeros(n+1)
    lam[primes]=np.log(np.flatnonzero(primes))
    for p in np.flatnonzero(primes[:mt.isqrt(n)+1]).tolist():
        q=p*p
        while q<=n:
            lam[q]=lam[p]
            q*=p
    return sp,primes,mu,li,lam

def divs(n,sp):
    out=[1]
    while n>1:
        p=int(sp[n])
        k=len(out)
        while n%p==0:
            n//=p
            out.extend([p*x for x in out[-k:]])
    return out

def audit(n):
    L=mt.log(n)
    z=int(mt.exp(.35*L**.8))
    y=mt.isqrt(n)+1
    sp,prime,mu,li,lam=sieve(n)
    ps=np.flatnonzero(prime[:z+1]).tolist()
    V=mt.prod(1-1/p for p in ps)
    M=.6601618158468696*n/L*mt.prod((p-1)/(p-2) for p in divs(n,sp) if p>2 and prime[p])
    R=sp>z
    R[1]=True
    M1=mu[:y+1]*R[:y+1]
    C=np.zeros(n+1,np.int32)
    Cabs=C.copy()
    for k in np.flatnonzero(M1).tolist():
        j=min(y,n//k)
        C[k:k*j+1:k]+=M1[k]*M1[1:j+1]
        Cabs[k:k*j+1:k]+=abs(M1[1:j+1])
    # exact convolution over each rough input, including prime powers
    if n<=480000:
        tau=np.zeros(n+1,np.int32)
        for i in np.flatnonzero(R).tolist():
            tau[i::i]+=1
        tau*=R
        lg=np.log(np.maximum(np.arange(n+1),1))
        left=np.zeros(n+1)
        right=np.zeros(n+1,np.int32)
        for i in np.flatnonzero(C).tolist():
            j=n//i
            left[i::i]-=C[i]*.5*tau[1:j+1]*lg[1:j+1]
            right[i::i]-=C[i]*R[1:j+1]
        for i in np.flatnonzero(M1).tolist():
            j=n//i
            left[i::i]+=2*M1[i]*lg[1:j+1]*R[1:j+1]
        right[:y+1]+=2*M1
        print("HB max errors",np.max(np.abs(left-lam*R)),np.max(np.abs(right-mu*R)))
        assert np.max(np.abs(left-lam*R))<1e-11 and (right==mu*R).all()
    m=np.flatnonzero(R[n-1:n//2:-1])+1
    r=n-m
    w=prime[m]*lam[m]
    def dot(x,b=mu[r]):
        return np.sum(x*b)/M
    rng=np.random.default_rng(n)
    c=np.zeros(n+1,np.int8)
    c[prime]=2*rng.integers(0,2,int(prime.sum()),dtype=np.int8)
    half=dot(w*c[m])
    c[prime]=2*rng.integers(0,2,int(prime.sum()),dtype=np.int8)
    c[r[prime[m]&prime[r]]]=2-c[m[prime[m]&prime[r]]]
    c[1]=2
    for i in range(1,n.bit_length()):
        ix=np.arange(2**i,min(n+1,2**(i+1)),dtype=np.int32)
        p=sp[ix]
        c[ix]=1+(c[p]-1)*(c[ix//p]-1)
    nu=mu[r]**2-c[r]*(mu[r]**2-mu[r])
    print('N z Y M',n,z,y,M)
    print('prime, rough Lambda, U-left, dual, half-left, HA2(z), Selberg, reflected, V',
          *[round(t,7) for t in (dot(w),dot(lam[m]*R[m]),dot(w*c[m]),dot(w*c[m],nu),
          half,dot(R[m]*(1.+mu[r])/V),dot(1+li[m]),dot(1-li[m]*li[r]),dot(w*~prime[r]))])
    # u,a split at exact algebraic thresholds, keeping separate definitions of L1
    cut=[]
    for k in [1,4]:
        t=int(n**(1+k/20))
        assert t**20<n**(20+k)<(t+1)**20
        cut.append(t)
    vals=np.zeros((2,9))
    example=None
    weights=defaultdict(float)
    full_diag=np.zeros(5)
    cert=defaultdict(int)
    # h=10^-10 makes f exactly the positive part on this finite range.
    assert 1/(2*n*L)>2e-10
    def F(d,b):
        return .5-mt.log(d)/mt.log(b)
    for x in m[prime[m] & (mu[r]!=0)].tolist():
        b=n-x
        h=sum(int(mu[d])*F(d,b) for d in divs(b,sp) if d*d<b)
        full_diag[0]+=lam[x]*mu[b]*h
    def log_bounds(j):
        k=j.bit_length()-1
        def logpart(s):
            return 2*sum(s**i/i for i in range(1,31,2))
        lo=k*logpart(Fraction(1,3))+logpart(Fraction(j-2**k,j+2**k))
        return int(lo*10**9),int(lo*10**9)+2
    for x in m[R[m]].tolist():
        b=n-x
        if x<=cut[0]//b or prime[x] or prime[b]:
            continue
        row=np.zeros((2,9))
        joint=0.
        terms=[]
        for u in divs(x,sp):
            v=x//u
            if v==1 or not Cabs[u] or u*b<=cut[0]:
                continue
            vds=divs(v,sp)
            lv=mt.log(v)
            t1=2*int(mu[u])*lv if u<=y else 0.
            t2=-.5*int(C[u])*len(vds)*lv
            # For nonzero II, a<=b, so a=1 contributes nothing.
            if mu[b]:
                for j in divs(b,sp):
                    if j*j>=b:
                        continue
                    for aa in divs(b//j,sp):
                        if aa*u<=cut[0]:
                            continue
                        cr=2*(int(mu[aa]) if aa<=y and aa*j==b else 0)-int(C[aa])
                        cl=(4*int(mu[u]) if u<=y else 0)-int(C[u])*len(vds)
                        coeff=cl*cr
                        if coeff:
                            joint+=coeff*.5*lv*F(j,b)
                            terms.append((coeff,v,j,b))
            for a in divs(b,sp):
                if not Cabs[a] or u*a<=cut[0]:
                    continue
                right=-int(C[a])
                tot=(t1+t2)*right
                l1=(abs(t1)+abs(t2))*abs(right)
                full=(abs(t1)+.5*int(Cabs[u])*len(vds)*lv)*int(Cabs[a])
                def small(j):
                    return min(d for d in divs(j,sp) if d<=y and j//d<=y and mu[d] and mu[j//d])
                d,e=small(u),small(a)
                assert d*(u//d)==u and e*(a//e)==a
                g=v*d*(b//a)*e
                block=[tot,abs(tot),l1,full,full*(g>=n),full*(u<=y or a<=y),
                       full*(x>=n//4),full*(mt.gcd(v*d,b//a*e)>1),tot*(mu[x]*mu[b]!=0)]
                row[0]+=block
                if u*a>cut[1]:
                    row[1]+=block
                if x>=n//4 and g>=n and d>1 and e>1 and mt.gcd(v*d,b//a*e)==1 and tot and not example:
                    example=(x,b,v,d,u//d,b//a,e,a//e,g)
                weights[d,e]+=tot
        vals+=row
        # explicit finite shadow on squarefree composite/composite rows.
        mult=5 if mu[x] and mu[b] and terms and all(k>0 for k,_,_,_ in terms) else 1
        full_diag[1:]+=[joint,abs(joint),mult**2*joint,mult>1]
        if n==480000:
            for k,v,j,b0 in terms:
                cert[v,j,b0]+=mult**2*k
    total=dot(lam[m]*R[m])
    for i,t in enumerate(cut):
        b=vals[i]/M
        print('theta I II abs-merged abs-by-s,t abs-raw AB>=N can-use-1 central gcd>1 sqfree-II',
              [.05,.20][i],round(total-b[0],7),*(round(p,7) for p in b))
    print('rho merged/by-s,t/raw, rms-random-row-pair/raw, sample',*(round(abs(vals[0,0])/p,7) for p in vals[0,1:4]),
          mt.sqrt(sum(x*x for x in weights.values()))/vals[0,3],example,flush=True)
    print('Bprime II-full abs-by-row shadow-II-full changed',*(round(x/M,7) for x in full_diag[:4]),int(full_diag[4]))
    if cert:
        bounds={j:log_bounds(j) for key in cert for j in key}
        lo=hi=0
        for (v,j,b),k in cert.items():
            vl,vh=bounds[v]
            dl,dh=bounds[j]
            bl,bh=bounds[b]
            l=vl*(bl-2*dh)//(4*bl)
            rgt=vh*(bh-2*dl)//(4*bh)+1
            lo+=min(k*l,k*rgt)
            hi+=max(k*l,k*rgt)
        print('shadow II certified units of 1e-9',lo,hi)
        assert lo*39>2*n*10**9 and log_bounds(n)[0]>13*10**9
        # Independent check with ungrouped HB factors on BOTH sides.
        sums=np.zeros(3)
        for x in m[R[m] & (mu[r]!=0)].tolist():
            b=n-x
            lterms=[]
            for p in divs(x,sp):
                if p>y or not mu[p]:
                    continue
                lterms.append((p,2*int(mu[p])*mt.log(x//p)))
                for q in divs(x//p,sp):
                    if q<=y and mu[q]:
                        for v1 in divs(x//p//q,sp):
                            lterms.append((p*q,-int(mu[p]*mu[q])*mt.log(v1)))
            rterms=[]
            for d in divs(b,sp):
                if d*d>=b:
                    continue
                j=b//d
                if j<=y:
                    rterms.append((j,2*int(mu[j])*F(d,b)))
                for p in divs(j,sp):
                    if p<=y:
                        for q in divs(j//p,sp):
                            if q<=y:
                                rterms.append((p*q,-int(mu[p]*mu[q])*F(d,b)))
            for u,lval in lterms:
                for a,rval in rterms:
                    sums[int(u*a>cut[0])]+=lval*rval
            sums[2]+=lam[x]*mu[b]*sum(int(mu[d])*F(d,b) for d in divs(b,sp) if d*d<b)
        print('ungrouped full I II rough Lambda total',sums/M)
        assert abs(sums[1]-full_diag[1])<1e-8 and abs(sums[0]+sums[1]-sums[2])<1e-8

if __name__=='__main__':
    for n in (60000,120000,240000,480000,1920000,7680000):
        audit(n)
