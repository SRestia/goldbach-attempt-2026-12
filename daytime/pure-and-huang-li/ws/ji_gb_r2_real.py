"""Rigorous enclosures using integer arithmetic for the true natural logarithm.
Run: D:/anaconda/python.exe -B ji_gb_r2_real.py
No SciPy, floating point or logarithm calls are needed for the enclosures.
"""
from fractions import Fraction
from math import isqrt
import numpy as np
from ji_gb_r2_checks import tables

NMAX = 2000000
P = 2**44
Q = 2**24
TERMS = 20
B = 2**18
# 2 * sum_{j>=20} (1/3)^(2*j+1) <= 3 * (1/3)^41.
assert P*3 < 3**(2*TERMS+1)
# The eighth distinct prime divisor would put the input out of range.
assert 2*3*5*7*11*13*17*19 > NMAX
LOG_ERR = (NMAX.bit_length()+7)*(5*TERMS+1)
UERR = 1 + (4*128*LOG_ERR*Q+P-1)//P
VERR = 1 + (LOG_ERR*Q+P-1)//P


def log_ratio(a, b):
    """Round down P*log((1+a/b)/(1-a/b)), with error < 5*TERMS+1."""
    assert 0 <= 3*a <= b
    t = P*a//b
    s = 0
    for j in range(TERMS):
        s += 2*t//(2*j+1)
        t = (t*a//b)*a//b
    # Each update by a/b loses <1 unit plus at most a third of the old
    # error. Thus each power is low by <1.5 units and each term by <4.
    return s


LOG2 = log_ratio(1,3)


def log_lower(p):
    k = p.bit_length()-1
    h = 1 << k
    return k*LOG2 + log_ratio(p-h, p+h)


def actual_logs(prime):
    ell = np.zeros(NMAX+1,dtype=np.int64)
    v = np.zeros_like(ell)
    for p in map(int,np.flatnonzero(prime)):
        z = log_lower(p)
        ell[p::p] += z
        k = p
        while k <= NMAX:
            v[k] = z
            k *= p
    assert int(ell.max()) < 16*P
    return ell,v//(P//Q)


def score(ell,mu,num,den):
    assert 2*den <= num <= 3*den and den <= 32
    # Each rad(n) has <=128 squarefree divisors, each summand in the
    # positive part <= den*16*P. The two inputs to the positive part
    # are lower logarithms with absolute error bounded by LOG_ERR.
    assert 128*den*16*P < 2**63 and num*16*P < 2**63
    x = np.zeros_like(ell)
    for d in range(1,isqrt(NMAX)+1):
        if mu[d] == 0:
            continue
        part = den*ell[d::d] - num*ell[d]
        x[d::d] += int(mu[d])*np.maximum(0,part)
    # d>sqrt(NMAX) is outside the support of the exact formula.
    return x//(den*(P//Q))


def limbs(x):
    high,low = np.divmod(x,B)
    assert int(abs(high).max()) < B
    assert len(x)*B*B < 2**63
    return high,low


def pair(x,y,dx,dy):
    """Enclose the actual pair sum in integer multiples of 1/Q^2."""
    xh,xl = limbs(x)
    yh,yl = limbs(y[::-1])
    exact = int(xh@yh)*B**2 + (int(xh@yl)+int(xl@yh))*B + int(xl@yl)
    error = int(abs(x).sum())*dy+int(abs(y).sum())*dx+len(x)*dx*dy
    return exact-error,exact+error


def pretty(interval):
    lo,hi = interval
    return "[%s, %s]" % (lo//Q**2,-((-hi)//Q**2))


def real_shadow(v,c,omega,sig,R):
    # All weights in this test are real expressions in the exact logarithms.
    # Only the signs and bounds of the denominators have to be certified.
    rev = lambda x:x[::-1]
    two = omega == 2
    s2 = np.where(two,c,0)
    P2 = pair(v,s2,VERR,UERR+VERR)
    H22 = pair(s2,s2,UERR+VERR,UERR+VERR)
    print("real shadow R, P2, H22", pretty(R),pretty(P2),pretty(H22))
    assert min(P2[0],H22[0]) > R[1] > 0
    def ratio(den):
        return Fraction(R[0],den[1]),Fraction(R[1],den[0])
    pp=(v>0)&(rev(v)>0)
    pc=((v>0)&rev(two))|(two&(rev(v)>0))
    cc=two&rev(two)
    assert not np.any(pp&pc | pp&cc | pc&cc)
    # 0 on powers/powers, 1+R/P2 on mixed power/two, 1-R/H22 on two/two.
    x,y = ratio(P2)
    j,k = ratio(H22)
    delta=[(pp,(-1,-1)), (pc,(x,y)), (cc,(-k,-j))]
    # Real U is exactly zero for these positions by the reflection identity.
    blank = (omega == 0) | ((omega % 2 == 1) & (omega > 1))
    free = blank | rev(blank)
    assert not np.any(free & (pp|pc|cc))
    for s,t in [(-1,-1),(-1,1),(1,-1),(1,1)]:
        group = (sig==s)&(rev(sig)==t)
        size = int(np.count_nonzero(group&free))
        lo,hi = [sum(d[i]*int(np.count_nonzero(group&mask)) for mask,d in delta)
                 for i in range(2)]
        print("neutral block",s,t,"size",size,"net change within",lo//1,-((-hi)//1))
        assert max(abs(lo),abs(hi)) < size
    print("All real shadow weight intervals lie in [0,2].")


def main():
    prime,sig,mu,omega,_,_ = tables(NMAX)
    ell,vs = actual_logs(prime)
    us = score(ell,mu,2,1)
    assert np.all(us[(omega%2==1)&(omega>1)]==0)
    for N in [65536,262144,1048576,1201200,2000000]:
        sl=slice(1,N)
        u,v=us[sl],vs[sl]
        c=u-v
        dc=UERR+VERR
        R=pair(v,v,VERR,VERR)
        print("N",N,"LambdaLambda, UU, LambdaU, CC",
              *(pretty(i) for i in (R,pair(u,u,UERR,UERR),pair(v,u,VERR,UERR),
                                     pair(c,c,dc,dc))))
        if N==1048576:
            real_shadow(v,c,omega[sl],sig[sl],R)
    for num,den in [(3,1),(5,2),(17,8),(65,32),(2,1)]:
        cs = score(ell,mu,num,den)-vs
        for N in [1048576,2000000]:
            sl=slice(1,N)
            u,v=us[sl],vs[sl]
            c=u-v
            print("critical",N,str(Fraction(num,den)),pretty(pair(c,cs[sl],dc,dc)))
    print("All interval checks passed. Q =",Q,"UERR =",UERR,"VERR =",VERR)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required.")
    main()
