"""Rigorous rational upper bound for the loss in the last step of the sieve."""
from fractions import Fraction as Q
from math import factorial


def log2_bounds():
    # log(2)=2*atanh(1/3).
    s=sum(Q(2,(2*j+1)*3**(2*j+1)) for j in range(20))
    return s,s+Q(9,8)*Q(2,41*3**41)


def exp_bounds(x):
    assert 0<x<4
    s=sum(x**k/factorial(k) for k in range(52))
    return s,s+x**52/factorial(52)/(1-x/53)


def constant_bounds():
    # c = T exp(-integral(1-exp(-u))/u) exp(integral_T^infty exp(-u)/u).
    # The first integral alternates with decreasing terms after T.
    T=12
    lo=sum(Q((-1)**(m+1)*T**m,m*factorial(m)) for m in range(1,81))
    hi=lo+Q(T**81,81*factorial(81))
    low=T/exp_bounds(hi)[1]
    # e>2.7, and exp(t) <= 1/(1-t) for 0<=t<1.
    rem=1/(T*Q(27,10)**T)
    high=T/exp_bounds(lo)[0]/(1-rem)
    return low,high


if __name__=="__main__":
    c,d=constant_bounds()
    l,u=log2_bounds()
    F2=c*(3-2*u)
    I2=d*(Q(13,4)-2*l)
    loss=4*(I2-1)/F2
    factor=Q(23,20)
    shell_cost=(3*factor+5)*factor
    margin=10-loss-shell_cost
    assert loss<Q(205,1000)
    assert margin>Q(77,1000)
    print('c lies in',float(c),float(d))
    print('F(2) >=',float(F2),'integral F <=',float(I2))
    print('loss upper',float(loss),'rough lower',float(10-loss))
    print('cost',str(shell_cost),'remaining margin',float(margin))
