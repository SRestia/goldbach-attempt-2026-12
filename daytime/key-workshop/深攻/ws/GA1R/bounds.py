"""Outward integer arithmetic, including log by the atanh series."""
import math
T=10**16
M=100000
S=499*M//100
def log(a,b):
    # 1<=a/b<=4, y<=3/5, y= (a-b)/(a+b).
    x=(a-b)*T//(a+b)
    t=x
    v=0
    for j in range(40):
        v+=2*(t//(2*j+1))
        t=t*x*x//(T*T)
    return v,v+1000
def bounds():
    # w = u omega(u), use monotonicity of w, not of omega
    a=[T]*(M+1)
    b=a.copy()
    for j in range(M,9*M):
        a.append(a[-1]+a[j-M]//(j+1))
        b.append(b[-1]+(b[j-M]+j-1)//j)
    h,H=log(16,9)
    lo=(a[-1]-T)**2-H**2
    hi=(b[-1]-T)**2-h**2
    print('10omega',a[-1]/T,b[-1]/T,'K',lo/T**2,hi/T**2)
    J=[0]
    U=[0]
    l,r=0,1000
    for j in range(3*M,S):
        L,R=log(j+1-2*M,M)
        J.append(J[-1]+l//(j+1-M))
        U.append(U[-1]+(R+j-M-1)//(j-M))
        l,r=L,R
    f,F=log(S-M,M)
    for j in range(3*M,S-M):
        f+=J[j-3*M]//(j+1)
        F+=(U[j+1-3*M]+j-1)//j
    print('linear lower',20*M*f/(S*T),20*M*F/(S*T),'upper',20*M*(T+J[-1])/(S*T),20*M*(T+U[-1])/(S*T))
    # rho(n)<=1/n! . print signed consequences
    c=(a[-1]+b[-1])/(2*T)-1
    print('parity deltas at d=1',c-h/T,2*c+1-3*(h/T)**2, (h/T)**2-1)
    # remaining triangle integral. primitive of (10-1/(1-3t))/t^2
    # -9/t -3 log(t/(1-3t)).
    area=36+2*(36-30-3*math.log(3))
    print('area',area,'local ceil',area*math.exp(-2*.5772156649015329))
    print('gamma lower check',sum(1/n for n in range(1,100001))-math.log(100000)-1/100000)
if __name__=='__main__':bounds()
