"""Integer certificates. All divisions in bounds are directed."""
from collections import deque
S=10**15
def up(a,b):
    return -(-a//b)

def logbounds(a,b):
    if a>2*b:
        l,h=logbounds(a,2*b)
        u,v=logbounds(2,1)
        return l+u,h+v
    # 1 <= a/b <= 2. log(a/b)=2*atanh((a-b)/(a+b)).
    assert b<=a<=2*b
    x,y=a-b,a+b
    v=sum((2*S*x**j)//(j*y**j) for j in range(1,36,2))
    return v,v+19     # 18 floors, tail < 1/S

def integrate(n,case):
    # Monotone decreasing integrands; rational Riemann sums.
    a=b=0
    for i in range(n+1):
        if case=='C':
            p,q,step=3*n+5*i,24*n,5
            u,v=logbounds(2*q-3*p,q)
        else:
            p,q,step=n+i,6*n,1
            u,v=logbounds((q-2*p)*q,p*(2*q-3*p))
        if i: a+=u*q*step//(p*(q-p))
        if i<n: b+=up(v*q*step,p*(q-p))
    print(case,a,b,'units of 1e-15')
    return a,b

def dickman(n):
    # upper recurrence from rho(t)*t=integral_{t-1}^t rho.
    assert n%1500==0
    buf=deque([S]*n); total=n*S; v=0
    for i in range(n+1,7*n+1):
        x=up(total,i)
        total+=x-buf.popleft()
        buf.append(x)
        if i==5986*n//1000: r=x
        if i==5*n: r5=x
        if 13*n//3<=i<6*n:
            j=6*n-i-1
            v+=up(4*n*x,(n+j)*(7*n-j))
    print('rho(5),rho(5.986),rho(7),positive integral <=',r5,r,x,v,'units of 1e-15')
    assert r<22*10**9 and v<250*10**9 and x<10**9

if __name__=='__main__':
    l,h=integrate(1000000,'C')
    assert 3630832*10**8<l<h<3630843*10**8
    assert integrate(10000,'O')[0]>47*S//100
    dickman(150000)
    a,b=logbounds(2992*497,10**6)
    assert 1000*a*100000>79514*499*S
    assert 2000*h*100000<145525*499*S
    assert 2000*l*logbounds(1994,1000)[0]*1000>1004*499*S*S
    print('sieve constants passed')
