"""Directed integer enclosures of the two base splines, 0 <= H <= 16."""
import os
os.environ["OMP_NUM_THREADS"]="1"
from math import gcd, isqrt, factorial
from array import array
import sys

def prove(B,H):
    assert B>=128 and H<=16 and B*H<65534
    # exp(1/B) lies in [lo/Q,hi/Q] by Taylor's formula.
    Q=10**40
    den=factorial(12)*B**12
    num=sum(den//(factorial(i)*B**i) for i in range(13))
    lo=Q*num//den
    hi=lo+1+(2*Q)//(den*13*B)+1
    bottom=top=Q
    logs=array('H',[0])
    for j in range(1,B*H+1):
        bottom=bottom*lo//Q
        top=(top*hi+Q-1)//Q
        assert bottom//Q==top//Q and bottom%Q>0
        count=bottom//Q+1-len(logs)
        logs.extend(array('H',[j-1])*count)
    n=len(logs)-1
    mu=array('b',[1])*(n+1)
    prime=bytearray([1])*(n+1)
    for p in range(2,n+1):
        if prime[p]:
            if p*p<=n: prime[p*p::p]=bytes((n-p*p)//p+1)
            for m in range(p,n+1,p): mu[m]=-mu[m]
            for m in range(p*p,n+1,p*p): mu[m]=0
    for p in [2,3,5]:
        for m in range(p,n+1,p): mu[m]=0
    # In cell i/B <= H <= (i+1)/B, positive terms use zB >= i-floor(B log k)-1;
    # negative terms use zB <= i+1-floor(B log k). We group by the starting cell.
    F=10**15
    groups=[[0,0,0] for _ in range(B*H+2)]
    pairs=0
    for d in range(1,isqrt(n)+1):
        if not mu[d]: continue
        for e in range(d,n//d+1,2):
            k=d*e
            s=mu[k]
            if not s: continue
            pairs+=1
            neg=int(s<0)
            a=logs[d]+neg
            b=logs[e]+neg
            w=s*((F+neg*(k-1))//k)*(1 if d==e else 2)
            r=logs[k]+1-2*neg
            assert r>=0
            g=groups[r]
            g[0]+=w
            g[1]+=w*(a*a+b*b)
            g[2]+=w*(logs[k]+neg)
    # Pascal shift of the lower polynomials for 2 F B^2 R and 2 F B^4 P.
    R=[0]*3
    P=[0]*5
    bad=[]; weak=[]
    for i,(w,u,v) in enumerate(groups[:B*H]):
        R[2]+=w
        P[2]+=2*u
        P[3]+=2*v
        P[4]+=w
        if R[0]<0 or P[0]<0: bad.append(i)
        if P[0]<100*F*B**3*(i+1): weak.append(i)
        a,b,c,d,e=P
        P=[a+b+c+d+e,b+2*c+3*d+4*e,c+3*d+6*e,d+4*e,e]
        a,b,c=R
        R=[a+b+c,b+2*c,c]
    print('B H n pairs',B,H,n,pairs,'sign failures',len(bad),'last weak cell',max(weak),'threshold',(max(weak)+1)/B)
    assert not bad and max(weak)<B*H-1
if __name__=='__main__': prove(int(sys.argv[1]),int(sys.argv[2]))

