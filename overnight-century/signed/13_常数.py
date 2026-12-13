"""signed 13。log 的奇次幂展开与单调 Riemann 和，系数全有理。"""
from fractions import Fraction as F

def logs(x,k=16):
    z=(x-1)/(x+1)
    assert 0<=z<=F(1,3)
    l=2*sum(z**(2*j+1)/(2*j+1) for j in range(k))
    return l,l+2*z**(2*k+1)/((2*k+1)*(1-z*z))

def w(s):
    a,b=logs(2*s*(F(3,2)-s),4)
    return 1/s-b/(1-s),1/s-a/(1-s)

def bound(gamma):
    l,u=logs(F(2))
    _,v=logs(F(3,2))
    n=4096
    h=(gamma-F(1,2))/n
    scale=10**12
    # w decreases over [1/2,8/15], since 2*s*(3/2-s) increases.
    assert F(1,2)<gamma<=F(8,15)
    I=F(sum((w(F(1,2)+h*i)[0]*scale).__floor__() for i in range(1,n+1)),scale)*h
    J=F(sum((w(F(1,2)+h*i)[1]*scale).__ceil__() for i in range(n)),scale)*h
    c=1-u+I+(1-gamma)*w(gamma)[0]
    d=1-l+J+(1-gamma)*w(gamma)[1]
    assert 0<c<d<2-u
    core=(2-2*u)*(1-u*u/2)+(2-u)*l-F(3,4)*u*u*(1+v)
    cost=(c-2+l)*(d+u)
    print("gamma",gamma,"all bounds scaled by 10^9")
    for name,value in (("c lower",c),("core lower",core),("box lower",cost),("margin lower",core+cost)):
        print(name,(value*10**9).__floor__())
    assert core>F(".86567")
    return core+cost
assert bound(F(".53"))>F(".7053")
assert bound(F(8,15))>F(".6897") # only the numerical limiting constant

