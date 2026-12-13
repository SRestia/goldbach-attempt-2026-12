"""Certificates for the two shift constants and the cap, then direct power-of-two stress tests."""
from fractions import Fraction as F
from math import factorial as fac
from measure import a,d,beta,constants,ps0,np,m,csv,win,segment,njit
def cert():
    def poly(x,k):
        return sum((-x)**i/fac(i) for i in range(k+1))
    aa,dd=F(1,4),F(79,100)
    def lower(x):return 1-poly(x,32)
    def upper(x):return 1-poly(x,33)
    be=(dd/aa)**2*(lower(aa)/upper(dd))*(lower(aa/2)/upper(dd/2))**2
    assert be>F(52438833,10**8)
    p=dd**2*poly(dd/2,33)/27
    c=(be-(aa/dd)**4/poly(dd-aa,33))*(1/dd-dd**2/27)
    assert p>F(1556,100000) and c>F(63,100)
    def gl(s,k):
        return int(16**s)*sum(F((-16)**i,fac(i))/(i+s) for i in range(k+1))
    g=gl(F(3,4),99)
    # Gamma(9/4) = 5/16 Gamma(1/4); t>=16 tail <= exp(-16)
    h=F(5,16)*(gl(F(1,4),100)+F(1,10**6))
    assert sum(F(16**i,fac(i)) for i in range(33))>10**6
    assert g>F(1225416,1000000) and h<F(1133004,1000000)
    x=F(42749,10000)
    y=F(6216,10000)
    assert 27**3*(g**3/(F(3,4)*6*h))**4>x**4
    assert (27*dd)**3*(g**4/(F(3,4)*24*2))**4>y**4
    loss=3*p*c*(x+y-F(2398125,10**6))**2
    print('beta lower, P, coefficient, Gamma bounds, loss',*[float(v) for v in [be,p,c,g,h,loss]],flush=True)
    assert loss>F(183,1000)
    z=[d**((k-1)/2)*m.pi**(k/2)/(m.gamma(k/2)*fac(k)) for k in range(4,30)]
    print('Z4 sqrt sum and loss bound',sum(z),sum(z)**2*beta/d,'threshold',(1-beta-.30)*d/beta,flush=True)

@njit
def stress(n,L,s,q,ps,fa,fd):
    np.random.seed(n+413)
    low=np.zeros((2,q//2))
    results=np.zeros(8)
    for start in range(1,n//2,65536):
        size=min(32768,(n//2-start+1)//2)
        l=segment(start,size,ps,fa,fd,L,n**.00001)
        r=segment(n-start-2*(size-1),size,ps,fa,fd,L,n**.00001)
        t=np.zeros_like(results)
        for i in range(size):
            b=start+2*i
            if b==1:continue
            j=size-i-1
            w=win(b/n)
            u=(b%q)//2
            v=q//2-1-u
            x,y=l[0][i]*w,r[0][j]*w
            X,Y=l[1][i]*w,r[1][j]*w
            P=2*(x*y-beta*X*Y)
            mul=1.
            t[0]+=P
            if min(l[2][i],r[2][j])>=3 and l[4][i] and r[4][j]:
                c=L/(d*max(l[1][i],r[1][j]))
                if min(l[2][i],r[2][j])>=4:
                    t[1]+=2*L*w*min(X,Y)
                    t[2]+=(1-c)*P
                if max(l[2][i],r[2][j])<=4:
                    t[3]+=(1-c)*P
                    mul=c if np.random.random()<1./c else 0.
                    t[4]+=1
                    t[5]+=int(mul>0)
                t[6]+=(1-c)*P
            low[0,u]+=mul*x
            low[0,v]+=mul*y
            low[1,u]+=mul*X
            low[1,v]+=mul*Y
            t[7]+=mul*mul*P
        results+=t
    return low,results

if __name__=='__main__':
    cert()
    with open('capcheck.csv','w',newline='') as f:
        out=csv.writer(f)
        out.writerow('k T Z4 loss4 loss34 edges kept loss3 shadowT shadowLow shadowH'.split())
        for k in range(20,31):
            n=2**k
            L,s,phi,q=constants(n)
            ps=ps0[ps0<=m.isqrt(n)]
            x=np.log(ps)/L
            gr,t=stress(n,L,s,q,ps,-np.expm1(-a*x),-np.expm1(-d*x))
            l=(gr*gr[:,::-1]).sum(axis=1)*(q/n)/(n*s)
            low=l[0]-beta*l[1]
            t[[0,1,2,3,6,7]]/=s*n
            out.writerow([k,*t,low,t[7]-low])
            f.flush()
            print(k,t.round(7),round(t[7]-low,6),flush=True)
