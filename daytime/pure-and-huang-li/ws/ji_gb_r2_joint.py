"""Exact simultaneous additive-line shadow for the signed and square tests.
Run D:/anaconda/python.exe -B ji_gb_r2_joint.py. No optimization packages.
"""
import math
from fractions import Fraction as F
import numpy as np
from ji_gb_r2_checks import tables
from ji_gb_r2_balanced_checks import factors


def selberg(n,limit,mu,lo):
    rows=[d for d in range(1,limit+1) if mu[d] and math.gcd(d,n)==1]
    def fac(d):
        while d>1:
            yield int(lo[d])
            d//=int(lo[d])
    ell={d:F(1,math.prod(p-2 for p in fac(d))) for d in rows}
    j=sum(ell.values())
    th={d:int(mu[d])*math.prod(p-1 for p in fac(d))*sum(
        ell[k] for k in rows if k%d==0)/j for d in rows}
    assert th[1]==1
    assert sum(th[d]*th[e]/math.prod(p-1 for p in fac(math.lcm(d,e)))
               for d in rows for e in rows)==1/j
    den=math.lcm(*(t.denominator for t in th.values()))
    a=np.zeros(n,dtype=np.int64)
    for d,t in th.items():
        a[d::d]+=int(den*t)
    assert int(abs(a).max())**2<2**63
    return (a*a)[1:],den**2,j


def data(n,V,W,tbl,lo,hi):
    pr,sign,mu,omega,_,_=tbl
    ell=lambda i:(int(i)**1024).bit_length()-1
    D=ell(W)-ell(V)
    h=np.zeros(n,dtype=np.int64)
    for i in range(1,W+1):
        h[i::i]+=int(mu[i])*min(D,ell(W)-ell(i))
    a=np.arange(1,n)
    h=h[1:]*(lo[1:]>2)
    p=pr[1:].astype(np.int64)*D
    ok=(mu[1:]!=0)&(np.gcd(a,n)==1)&(hi[1:].astype(np.int64)*V<=n)
    o=h*(ok&(omega[1:]>=3)&(omega[1:]%2==1))
    e=h*(ok&(omega[1:]>=2)&(omega[1:]%2==0))
    z=h*(ok&(omega[1:]==2))
    return D,p,h,o,e,z,sign[1:]


def dot(x,y):
    assert int(abs(x).max())*int(abs(y).max())*len(x)<2**63
    return int(x@y[::-1])


def construct(n,profile,sel,verbose=False):
    D,p,h,o,e,z,sig=profile
    G,L,J=sel
    R=dot(p,p)
    comp=(p==0)&(np.arange(1,n)>1)
    assert R>0
    # All changes take place where H=P+O+E and where the two-prime layer vanishes.
    clean=(h==p+o+e)&(z==0)&(np.arange(1,n)>1)
    a,b,c=(x*clean for x in (p,o,e))
    assert dot(a,a)==R
    free=clean&(p==0)&(o==0)&(e==0)
    PP=(a!=0)&(a[::-1]!=0)
    def capacity(x,y):
        return dot(abs(x),abs(y))
    caps=[capacity(x,y) for x,y in [(a,b),(a,c),(b,b),(b,c)]]
    if verbose:
        print("capacity vs R",*[round(u/R,4) for u in caps])
    # The free parameter is the increment in [P,E], relative to R.
    left=max(F(0),1-F(caps[0],R),(1-F(caps[2],R))/2)
    right=min(F(1),F(caps[1],R),F(caps[3],R))
    if left>right or min(caps)==0:
        return False
    test_groups=[]
    for x,y in [(a,b),(a,c),(b,b),(b,c)]:
        prod=x*y[::-1]
        if x is not y:
            prod=prod+prod[::-1]
        test_groups.append((prod>0,prod<0))
    # Count the change in an oriented cross moment on a symmetric set.
    base=[PP]+[mask for pair in test_groups for mask in pair]
    linear=[]
    for x in [a,b,c]:
        assert int(abs(x).max())*int(G.max())*len(x)<2**63
        test=x*G[::-1]
        linear.append([int(test[mask].sum()) for mask in base])
    for t in [(left+right)/2,left,right]+[left+(right-left)*F(i,10) for i in range(1,10)]:
        weights=[F(-1)]
        for amt,cap in zip([1-t,t,2*t-1,-t],caps):
            weights.extend([amt*R/cap,-amt*R/cap])
        delta=list(zip(base,weights))
        good=True
        for x,line in zip([a,b,c],linear):
            target=-sum(u*w for u,w in zip(line,weights))
            cap=capacity(x,G*free)
            if abs(target)>cap or not cap:
                good=False
                if verbose and t==(left+right)/2:
                    print("neutral capacity ratio",float(abs(target)/max(1,cap)))
                break
            for sn in (1,-1):
                mask=(sn*x>0)&free[::-1]
                delta.append((mask|mask[::-1],sn*target/cap))
        if not good:
            continue
        for s,u in [(-1,-1),(-1,1),(1,1)]:
            group=((sig==s)&(sig[::-1]==u))|((sig==u)&(sig[::-1]==s))
            restore=group&free&free[::-1]
            loss=-sum(int((mask&group).sum())*w for mask,w in delta)
            if abs(loss)>int(restore.sum()):
                good=False
                break
            delta.append((restore,loss/max(1,int(restore.sum()))))
        if not good:
            continue
        seen=np.zeros(n-1,dtype=bool)
        for mask,w in delta:
            assert isinstance(w,F) and abs(w)<=1 and not np.any(mask&seen)
            seen|=mask
            assert np.array_equal(mask,mask[::-1])
        def change(x,y):
            assert int(abs(x).max())*int(abs(y).max())*len(x)<2**63
            test=x*y[::-1]
            return sum(int(test[mask].sum())*w for mask,w in delta)
        for x,y in [(p,h),(h,h),(h,e),(h,z),(e,e),(o,h),(e,z),(o,z),
                    (p,z),(z,z),(p,G),(o,G),(h,G),(e,G)]:
            assert change(x,y)==0
        for s in [-1,1]:
            for u in [-1,1]:
                assert change((sig==s).astype(np.int64),(sig==u).astype(np.int64))==0
        assert change(p,p)==change(o,o+2*e)==-R
        wc_delta=L*change(o,h*comp)-D*change(o,G*comp)
        if wc_delta:
            print("OWc delta",wc_delta)
            continue
        owc=L*dot(o,h*comp)-D*dot(o,G*comp)
        assert owc>0
        raw=F(dot(o,o+2*e),D**2)
        killed=raw-F(R,D**2)
        slope=F(owc,D**2*L)
        cut=-killed/slope
        assert F(1,64)<cut<F(1,32)
        print("shadow zero parameter",cut,"nearby 1/64 and 1/32",
              killed+slope/64,killed+slope/32)
        # A genuine integer-valued checksum not imposed on this shadow.
        # Compare mass in the first divisor row which changes.
        first=None
        for div in range(2,101):
            moved=sum(w*int(m[div-1::div].sum()) for m,w in delta)
            if moved:
                first=div
                print("first changed raw row",div,"difference",moved)
                break
        assert first is not None
        print("joint N, cutoff denominator, G denominator, J, R",n,D,L,J,R//D**2)
        print("PP, OF, OWc, PG, -OG, EE, HH, PH, HE",F(R,D**2),F(dot(o,o+2*e),D**2),
              F(owc,D**2*L),F(dot(p,G),D*L),-F(dot(o,G),D*L),
              F(dot(e,e),D**2),F(dot(h,h),D**2),F(dot(p,h),D**2),F(dot(h,e),D**2))
        print("shadow OF",F(dot(o,o+2*e)-R,D**2),
              "t",t,"changes",[(int(m.sum()),str(1+w)) for m,w in delta if m.any()])
        return True
    return False


def main():
    n=1077422
    tbl=tables(n-1)
    lo,hi=factors(n-1,tbl[0])
    assert np.flatnonzero(tbl[0][1:]&tbl[0][:0:-1])[0]+1==601
    # W=V+1 gives exactly the same cutoff with true real logarithms:
    # no integer is strictly between V and W.
    for V,W in [(300,600),(400,401)]:
        profile=data(n,V,W,tbl,lo,hi)
        T=13
        sel=selberg(n,T,tbl[2],lo)
        print("joint V,W,T",V,W,T)
        assert construct(n,profile,sel,True)
    print("Both simultaneous shadows passed.")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
