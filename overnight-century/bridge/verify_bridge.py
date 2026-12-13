"""Century bridge: fixed-point integer enclosure, no floating-point decisions."""
from math import isqrt
M=10**6
U=10**18

def ceildiv(a,b):
    return -(-a//b)

def logstep(n):
    # Scale * log(1+1/n), via 2*atanh(1/(2n+1))
    z=2*n+1
    p=z
    lo=err=0
    k=1
    while p<=4*U:
        lo+=2*U//(k*p)
        err+=1
        p*=z*z
        k+=2
    return lo,lo+err+1

def nprod(x,y):
    a,b=x
    c,d=y
    return min(a*c,a*d,b*c,b*d)//U,ceildiv(max(a*c,a*d,b*c,b*d),U)

def check():
    mu=[1]*(M+1)
    phi=list(range(M+1))
    squarefree_factor=[1]*(M+1)
    sl=sh=2*U
    ah=2*U
    rank2=3415*U//1000
    rank4=U
    for p in range(2,M+1):
        if phi[p]!=p:
            continue
        for d in range(p,M+1,p):
            phi[d]-=phi[d]//p
            mu[d]*=-1
            if p>2:
                squarefree_factor[d]*=p-1
        for d in range(p*p,M+1,p*p):
            mu[d]=0
        if p>2:
            if p<=10000:
                sq=isqrt(p*U*U)
                rank2+=ceildiv(rank2*U,(p-1)*(sq-U))
            if p<83:
                fourth=isqrt(isqrt(p*U**4))+1
                rank4=ceildiv(rank4*(p-1)*U,(p-1)*U-fourth)
            den=(p-1)**2
            sl=sl*(den-1)//den
            sh=ceildiv(sh*(den-1),den)
            ah=ceildiv(ah*(den+1),den)
    print("Rankin products upper",rank2,rank4)
    assert rank2<10*U and rank4<29*U
    # sum 1/(p-1)^2, p>M, at most 1/(M-1).
    sl=sl*(M-2)//(M-1)
    ah=ceildiv(ah*(M-1),M-2)
    assert 13203*U//10000<sl and sh<13204*U//10000
    assert ah<282644*U//100000
    print("S2",sl,sh,"abs Euler upper",ah,"scale",U)
    asum=0
    for n in range(1,62501):
        asum+=U//(n*squarefree_factor[n])
        if n==316:
            print("abs tail r>316",ah-asum)
            assert ah-asum<=55*U//1000
        if n==62500:
            print("abs tail r>62500",ah-asum)
            assert ah-asum<=U//1000
    bl=bh=ml=mh=tl=th=0

    for n in range(1,M+1):
        if n%2:
            c=mu[n]*U
            ml+=c//phi[n]
            mh+=ceildiv(c,phi[n])
            tl+=c*n//phi[n]
            th+=ceildiv(c*n,phi[n])
        if n>=50:
            assert bl>1317*U//1000, (n,bl)
        if n>=1000:
            assert bh<1325*U//1000, (n,bh)
        if n>=10000:
            assert bh<1323*U//1000,(n,bh)
        if n<=10000 or n==M:
            fl=bl-mh+tl//n
            fh=bh-ml+ceildiv(th,n)
            if n<=49:
                assert min(n*ml-th,(n+1)*ml-th)>=0,(n,ml,th)
            if n==M:
                assert 13203*U//10000<fl and fh<13204*U//10000
            if 50<=n<1000:
                R=max(abs(i*m-t) for i in [n,n+1] for m in [ml,mh] for t in [tl,th])
                assert fh+ceildiv(R,n*n)<1373*U//1000,(n,fh,R)
            if n==50:
                assert fl>1317*U//1000
            if n==3000:
                assert fh<1327*U//1000
            if n==10000:
                assert fh<1323*U//1000
            if n in (50,1000,3000,10000):
                print("n",n,"F",fl,fh,"B",bl,bh)
        if n==M: break
        x,y=nprod((ml,mh),logstep(n))
        bl+=x
        bh+=y
    print("B(10^6)",bl,bh)
    print("All integer enclosure tests passed.")
if __name__=="__main__":
    check()



