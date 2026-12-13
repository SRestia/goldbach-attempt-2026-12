"""Exact arithmetic for the numerical constants of the one-dimensional sieve.

No tables are imported. Rational endpoint sums majorize each integral.
"""
from fractions import Fraction as Q
from math import factorial


def exp_interval(t, k=100):
    """Bounds for exp(t) for nonnegative rational t."""
    assert 0 <= t < k//2
    term=Q(1)
    y=term
    for i in range(1,k+1):
        term*=t/i
        y+=term
    return y,y+2*term*t/(k+1)


def log_interval(x,n=26):
    """For 1 <= x <= 10, positive Taylor series in (x-1)/(x+1)."""
    assert 1<=x<=10
    z=(x-1)/(x+1)
    term=z
    y=Q(0)
    for j in range(n):
        y+=term/(2*j+1)
        term*=z*z
    return 2*y,2*y+2*term/((2*n+1)*(1-z*z))


def constant():
    # log c = log 10 + int_0^10 (exp(-t)-1)/t dt
    #             + int_10^infty exp(-t)/t dt.
    a,b=log_interval(Q(10),n=100)
    lo=sum(Q((-10)**k,k*factorial(k)) for k in range(1,102))
    hi=lo+Q(10**102,102*factorial(102))
    a+=lo
    b+=hi+1/(10*exp_interval(Q(10))[0])
    cmin=1/exp_interval(-a)[1]
    cmax=1/exp_interval(-b)[0]
    print('c',float(cmin),float(cmax))
    assert cmin>Q(5614,10000) and cmax<Q(5615,10000)
    return Q(5614,10000),Q(5615,10000)


def proof():
    c,d=constant()
    u=Q(43,10)
    sigma=Q(496,1000)
    s=sigma*u
    start=(s-1)/2
    # F(t)=ct on [0,1], F(t)=c(2t-1-t log t) on [1,2].
    part0=log_interval(1/start)[1]/c-1+start
    steps=500
    part1=Q(0)
    # Use an integer ceiling after every summand to avoid huge denominators.
    def up(x):
        return Q(-((-10**10*x.numerator)//x.denominator),10**10)
    for j in range(steps):
        t=1+Q(j,steps)
        F=c*(2*t-1-t*log_interval(t,10)[1])
        part1+=up(1/F-1)/steps
    # int_0^2 F(t) dt = c(13/4 - 2 log 2).
    l2,r2=log_interval(Q(2))
    tail=(d*(Q(13,4)-2*l2)-1)/(c*(3-2*r2))
    print('parts',*[float(v) for v in (part0,part1,tail)])
    lower=1-2*(part0+part1+tail)/s
    print('sifting lower',float(lower))
    assert lower>Q(98,1000)
    F2=c*c/2
    # Four large primes by the sieve applied to two linear forms.
    cost=u/(Q(48,100)**2*F2)*(u-4)**3/144
    print('quartic upper',float(cost))
    assert cost<Q(23,1000)
    gap=3*Q(8,100)-7*Q(24,1000)
    print('weighted gap',gap)
    assert gap>Q(7,100)
    improved=cost*d
    print('refined quartic upper',float(improved))
    assert improved<Q(126,10000)
    soft=exp_interval(Q(1,2))[1]/c
    print('soft upper',float(soft))
    assert soft<3
    improved_gap=(3*Q(98,1000)-7*Q(126,10000))/8
    print('refined gap',improved_gap)
    assert improved_gap>Q(1,40)
    assert (Q(1,40)-Q(3,125))/(9+Q(1,125))>Q(1,10000)


if __name__=='__main__':
    proof()
