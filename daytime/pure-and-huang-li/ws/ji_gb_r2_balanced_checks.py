"""Finite checks for the sharp divisor cutoff in ji_gb_r2_balanced.md.

Run with D:/anaconda/python.exe -B ji_gb_r2_balanced_checks.py
The test uses finite V,W,z, not the asymptotic parameter choices.
All reported moment numerators use exact integer arithmetic.
"""
from fractions import Fraction
from math import isqrt,gcd
import numpy as np
from ji_gb_r2_checks import tables


def dot(x,y):
    assert x.dtype==y.dtype==np.int64
    assert int(abs(x).max())*int(abs(y).max())*len(x)<2**63
    return int(x @ y[::-1])


def factors(limit,prime):
    least=np.full(limit+1,limit+1,dtype=np.int32)
    greatest=np.zeros(limit+1,dtype=np.int32)
    for p in np.flatnonzero(prime)[::-1]:
        least[p::p]=p
    for p in np.flatnonzero(prime):
        greatest[p::p]=p
    return least,greatest


def shadow(N,V,W,z,dx,den,p,h,d,zz,e,sig,om,even,odd):
    t=(om>=3)&(d!=0)&(e==0)&(h==d)
    big=(p>0)&(p==h)
    tp=t*abs(d)
    ev=(even!=0)
    R,A,B=dot(p,p),dot(big*p,tp),dot(tp,tp)-dot(tp*ev,tp*ev)
    loss_hp=dot(h*(p>0),p)
    loss_hh=dot(h*(p>0),h*(p>0))
    assert 2*loss_hp-loss_hh==R
    print("capacity",N,V,W,z,"R,HP,A,B",R,loss_hp,A,B)
    if not (A>=loss_hp>0 and B>=R>0):
        return False
    pp=(p>0)&(p[::-1]>0)
    pt=(big&t[::-1]) | (t&big[::-1])
    tt=t&t[::-1]&~(ev&ev[::-1])
    for mask in (pt,tt):
        assert not np.any(mask&((e!=0)|(e[::-1]!=0)|(zz!=0)|(zz[::-1]!=0)))
    # The changes to the additive-line weights, in both orientations.
    delta=[(pp,Fraction(-1))]
    for sign in (-1,1):
        delta.append((pt & (np.sign(d+d[::-1])==sign),Fraction(sign*loss_hp,A)))
        delta.append((tt & (np.sign(d*d[::-1])==sign),-Fraction(sign*R,B)))
    free=(h==0)&(p==0)&(d==0)&(zz==0)&(e==0)&(even==0)&(odd==0)
    for s,u in [(-1,-1),(-1,1),(1,1)]:
        group=((sig==s)&(sig[::-1]==u)) | ((sig==u)&(sig[::-1]==s))
        restore=group&(free|free[::-1])
        size=int(restore.sum())
        loss=-sum(v*int((mask&group).sum()) for mask,v in delta)
        assert size>=abs(loss)
        delta.append((restore,loss/size))
    seen=np.zeros(len(group),dtype=bool)
    for mask,v in delta:
        assert not np.any(mask&seen)
        seen|=mask
        assert -1<=v<=1
        assert np.array_equal(mask,mask[::-1])
    def change(test):
        return sum(v*int(test[mask].sum(dtype=np.int64)) for mask,v in delta)
    for s in (-1,1):
        for u in (-1,1):
            assert change((sig==s)&(sig[::-1]==u))==0
    for x,y in [(h,p),(h,h),(h,zz),(p,zz),(zz,zz),(even,even),
                (e,p+zz-h),(e,zz),(e,d),(e,e)]:
        assert change(x*y[::-1])==0
    assert change(p*p[::-1])==change(d*d[::-1])==-R
    assert change(odd*(odd+2*even)[::-1])==-R
    print("balanced shadow",N,V,W,z,"D0,D1",dx,dx-R,"counts and weights",
          [(int(mask.sum()),str(1+v)) for mask,v in delta])
    return True


def check(N,V,W,z,tbl,lo,hi,attempt):
    prime,sig,mu,omega,_,_=tbl
    assert z<V<W<isqrt(N)
    ell=lambda x:(int(x)**1024).bit_length()-1
    den=ell(W)-ell(V)
    assert den>0
    taper=np.zeros(N+1,dtype=np.int64)
    k=np.zeros(N+1,dtype=np.int64)
    for r in range(1,W+1):
        taper[r]=min(den,ell(W)-ell(r))
        k[r::r]+=int(mu[r])*taper[r]
    assert np.all(k[2:V+1]==0)
    ii=slice(1,N)
    n=np.arange(1,N)
    a,b=lo[ii],hi[ii]
    om=omega[ii]
    h=k[ii]*(a>z)
    p=prime[ii].astype(np.int64)*den
    d=h*((mu[ii]!=0)&(np.gcd(n,N)==1)&(om>=3)&(b.astype(np.int64)*V<=N))
    # Dividing n by its least prime distinguishes a semiprime.
    ok=(n>=2)&(a>V)&(b>W)&(prime[n//a])
    zz=np.zeros(N-1,dtype=np.int64)
    zz[ok]=den-taper[a[ok]]
    # The finite version includes p=p' at full weight; it is exceptional
    # in the proof and has no effect on the asymptotic.
    e=h-p-zz-d
    bad=((n<=W**2)|((mu[ii]==0)&(a>z))|((np.gcd(n,N)>1)&(a>z)))
    assert np.all(e[~bad]==0)
    r,dd=dot(p,p),dot(d,d)
    pz,zz2=dot(p,zz),dot(zz,zz)
    hh,hp,hz=dot(h,h),dot(h,p),dot(h,zz)
    err=dot(e,e)-2*dot(e,h-p-zz)
    assert dd==r+2*pz+zz2+hh-2*hp-2*hz+err
    # E includes the two-prime layer. Test the parity decomposition,
    # not a size claim about the asymptotic remainders at finite N.
    ok2=(mu[ii]!=0)&(np.gcd(n,N)==1)&(a>z)&(b.astype(np.int64)*V<=N)
    even=h*(ok2&(om>=2)&(om%2==0))
    odd=d*(om%2==1)
    er=h-p-odd-even
    assert np.all(er[~bad]==0)
    ee=dot(even,even)
    oo=dot(odd,odd)
    oe=dot(odd,even)
    assert oo+2*oe+ee==r+hh-2*hp+dot(er,er)-2*dot(er,h-p)
    if N in [1048576,2000000]:
        print("even",N,V,W,z,den,"oo,oe,ee,o(o+2e)",oo,oe,ee,oo+2*oe)
    print("balanced",N,V,W,z,den, r,dd,pz,zz2,hh,hp,hz,err,
          "D/R",round(dd/r,6))
    if attempt:
        return shadow(N,V,W,z,dd,den,p,h,d,zz,e,sig[ii],om,even,odd)
    return False


def small_inverse_checks():
    # Fourth moment by counting pairs of units, without floating point.
    # Also test the inverse-energy split for short sets, including B=0.
    count=0
    singular_cases=0
    for m in range(2,201):
        units=[u for u in range(1,m) if gcd(m,u)==1]
        inv={u:pow(u,-1,m) for u in units}
        buckets={}
        for x in units:
            for y in units:
                key=((x+y)%m,(inv[x]+inv[y])%m)
                buckets[key]=buckets.get(key,0)+1
        tau3=sum(1 for a in range(1,m+1) if m%a==0
                   for b in range(1,m//a+1) if m//a%b==0)
        assert sum(v*v for v in buckets.values())<=2*tau3*m*m
        U=isqrt(m)
        for u in units:
            if u>U: break
            for v in units:
                if v>U: break
                s=(inv[u]+inv[v])%m
                Amax=isqrt(m*U)
                A=min(range(1,Amax+1),key=lambda a:min(a*s%m,-a*s%m))
                B=(A*s+m//2)%m-m//2
                assert abs(B)*(Amax+1)<=m
                if B==0:
                    singular_cases+=1
                    assert (u+v)%gcd(s,m)==0
                else:
                    k,rem=divmod(B*u*v-A*(u+v),m)
                    assert rem==0 and (B*u-A)*(B*v-A)==A*A+B*k*m!=0
                count+=1
    print("inverse checks moduli 2..200, pairs, B=0",count,singular_cases)


def all_centers(tbl,lo,bits=20,z=3):
    """All N=4p in a dyadic interval, with V=floor(sqrt(limit)/2),W=V+1,z=2 or 3.
    Work modulo an NTT prime and certify unique signed reconstruction
    by the Cauchy bound on each integer convolution coefficient.
    """
    limit=1<<bits
    V=isqrt(limit)//2
    assert limit<=len(lo) and 16<=bits<=21
    mod=998244353
    assert (mod-1)%limit==0
    root=pow(3,(mod-1)//limit,mod)
    assert pow(root,limit,mod)==1 and pow(root,limit//2,mod)==mod-1
    assert mod**2<2**63
    ix=np.arange(limit,dtype=np.int64)
    rev=np.zeros_like(ix)
    for _ in range(bits):
        rev=2*rev+(ix&1)
        ix>>=1
    roots=np.empty(limit,dtype=np.int64)
    roots[0]=1
    for j in range(bits):
        h=1<<j
        roots[h:2*h]=roots[:h]*pow(root,h,mod)%mod
    def ntt(x,inverse=False):
        a=x[rev]%mod
        for j in range(bits):
            m=1<<j
            view=a.reshape((-1,2*m))
            left=view[:,:m]
            right=view[:,m:]
            step=limit//(2*m)
            r=roots[:limit//2:step] if not inverse else roots[(-np.arange(m)*step)%limit]
            v=right*r%mod
            right[:]=(left-v)%mod
            left[:]=(left+v)%mod
        if inverse:
            a=a*pow(limit,-1,mod)%mod
            a[a>mod//2]-=mod
        return a
    pr,_,mu,om,_,_=tbl
    k=np.zeros(limit,dtype=np.int64)
    for d in range(1,V+1):
        k[d::d]+=int(mu[d])
    # n=N/4 is prime. The only odd composite multiple <N is 3n,
    # which has K(3n)=0 since n>V and V>3.
    assert z in [2,3]
    sl=slice(1,limit,2)
    good=(lo[sl]>z)&(mu[sl]!=0)
    p=pr[sl].astype(np.int64)
    o=k[sl]*(good&(om[sl]>=3)&(om[sl]%2==1))
    e=k[sl]*(good&(om[sl]>=2)&(om[sl]%2==0))
    def pad(x):
        return np.pad(x,(0,limit-len(x)))
    for x,y in [(p,p),(e,e),(o,o+2*e)]:
        assert int(x@x)*int(y@y)*4<mod**2
    ph=ntt(pad(p))
    eh=ntt(pad(e))
    oh=ntt(pad(o))
    totals=[ntt(x,True) for x in (ph*ph%mod,eh*eh%mod,oh*((oh+2*eh)%mod)%mod)]
    ns=4*np.flatnonzero(pr[:limit//4+1])
    ns=ns[ns>=limit//2]
    for n in ns[::200]:
        count=n//2
        for x,y,z0 in [(p,p,totals[0]),(e,e,totals[1]),(o,o+2*e,totals[2])]:
            assert int(x[:count]@y[count-1::-1])==int(z0[count-1])
    pp,ee,of=(x[ns//2-1] for x in totals)
    assert np.all(pp>0)
    print("NTT N=4p sample size,range",len(ns),ns[0],ns[-1],"V,W,z",V,V+1,z)
    print("NTT nonpositive OF, EE negative/zero/positive",int((of<=0).sum()),
          int((ee<0).sum()),int((ee==0).sum()),int((ee>0).sum()))
    for name,v in [("PP",pp),("OF",of),("EE",ee),("OF-PP",of-pp)]:
        w=np.sort(v)
        print("NTT",name,"min/median-index/max/sum",
              int(w[0]),int(w[len(w)//2]),int(w[-1]),int(w.sum()))
    # Min/max fractions by integer cross multiplication, no rounded order.
    for choose in (min,max):
        i=choose(range(len(ns)),key=lambda i:Fraction(int(of[i]),int(pp[i])))
        print("NTT OF/PP extreme",ns[i],of[i],pp[i],ee[i])


def main():
    small_inverse_checks()
    nmax=1<<21
    tbl=tables(nmax)
    lo,hi=factors(nmax,tbl[0])
    print("balanced N V W z den R DD PZ ZZ HH HP HZ E D/R (moments scaled by den^2)")
    made=False
    for N in [65536,262144,1048576,1201200,2000000]:
        for V,W,z in [(isqrt(N)//4,isqrt(N)//2,2),
                      (isqrt(N)//2,3*isqrt(N)//4,2),
                      (4*isqrt(N)//5,9*isqrt(N)//10,2),
                      (9*isqrt(N)//10,isqrt(N)-1,2),
                      (isqrt(N)-2,isqrt(N)-1,2),
                      (isqrt(N)//2,3*isqrt(N)//4,5)]:
            if check(N,V,W,z,tbl,lo,hi,N==1048576 and not made):
                made=True
    assert made
    for bits in range(17,22):
        all_centers(tbl,lo,bits)
        all_centers(tbl,lo,bits,2)
    print("Balanced identities passed. Shadow constructed:",made)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required.")
    main()
