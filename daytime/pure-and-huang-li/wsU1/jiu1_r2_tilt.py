"""Ordered decompositions, x,y>=2. Coefficient and dyadic slope checks are exact."""
import json
import math
import numpy as np
from fractions import Fraction
from jiu1_r2_check import factor_tables

def counts(n,w):
    x=w[2:n-1]
    y=x[::-1]
    d=x+y-2
    D=np.bincount(d)
    B=np.bincount(d[((x&1)==1)&((y&1)==1)],minlength=len(D))
    assert D.sum()==n-3 and B[0]==D[0] and (B[1::2]==0).all()
    return D.tolist(), B.tolist()

def ratio(d,b,t):
    def eval_poly(c,t):
        num=0
        den=1
        for v in c[::-1]:
            num=num*t.numerator+v*den*t.denominator
            den*=t.denominator
        return Fraction(num,den)
    d1,b1,d2,b2=eval_poly(d,t),eval_poly(b,t),eval_poly(d,t/2),eval_poly(b,t/2)
    if b1==0 or d2==0: return None
    h=b1/d1
    resp=b2*d1/(b1*d2)
    bound=(4*b2-b1)/3
    assert bound<=d[0]
    return dict(t=str(t),H=float(h),response=float(resp),passed=bool(resp>Fraction(3,5)),
                D=float(d1),S=float(b1),D2_over_D=float(d2/d1),
                algebraic_lower=float(bound),test_exact=str(resp) if t==Fraction(1,16) else None)

def experiment(n,w):
    D,B=counts(n,w)
    ell=math.log(math.log(n))
    j0=max(0,math.ceil(3*math.log2(ell)))
    j1=(n.bit_length()-1)//2
    rows={}
    for name,keep in [('real',D[0]),('one_unordered',1 if D[0]%2 else 2),('erase',0)]:
        d=D.copy()
        b=B.copy()
        d[0]=b[0]=keep
        candidates={j:ratio(d,b,Fraction(1,2**j)) for j in range(0,j1+3)}
        inside=[z for j,z in candidates.items() if j0<=j<=j1 and z]
        rows[name]=dict(kept=keep,passes=sum(z['passed'] for z in inside),
            tested=len(inside),best=max(inside,key=lambda z:z['response']) if inside else None,
            values=[candidates[j] for j in sorted({0,4,j0,j1})])
    # Remove all prime rows and keep only equally signed factors.
    d=[v if i>0 and i%2==0 else 0 for i,v in enumerate(D)]
    b=B.copy()
    b[0]=0
    same=ratio(d,b,Fraction(1,2**j1))
    return dict(n=n,D=D,B=B,ell=ell,first=j0,last=j1,rows=rows,erase_and_same=same)

if __name__=='__main__':
    cases=[210,1024,2310,4096,5790,10000,16384,30030,65536,100000,262144,
           510510,1000000,1048576,2097152,3003000,4194304,8388608]
    _,omega=factor_tables(max(cases))
    results=[experiment(n,omega) for n in cases]
    best=[]
    for n in range(100,3002,2):
        D,B=counts(n,omega)
        D[0]=B[0]=0
        ell=math.log(math.log(n))
        j=max(0,math.ceil(3*math.log2(ell)))
        r=ratio(D,B,Fraction(1,2**j))
        if r: best.append((r["response"],n,r["passed"]))
    print(json.dumps(dict(rows=results,erased_small_peak=max(best),erased_small_tested=len(best),
                          erased_small_passed=sum(z[2] for z in best)),indent=2))
