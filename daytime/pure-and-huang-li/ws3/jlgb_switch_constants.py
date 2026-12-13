"""Rational enclosure for the three-prime switching calculation."""
from fractions import Fraction as Q
from jlgb_shape_constants import constant, log_interval


def up(x):
    return Q(-((-10**12*x.numerator)//x.denominator),10**12)


def log_up(t):
    assert 1<=t<=2
    # For 1 <= t <= 2 the expansion variable is at most 1/3.
    return log_interval(t,10)[1]


def verify(steps=2000):
    c,d=constant()
    sigma=Q(999,2000)
    alpha=Q(1,10)
    beta=Q(61,200)
    s=sigma/alpha

    def Fmin(t):
        if t<=1:
            return c*t
        t=min(t,Q(2))
        return c*(2*t-1-t*log_up(t))

    v=(s-1)/2
    tail=(d*(Q(13,4)-2*log_interval(Q(2))[0])-1)/Fmin(2)
    lo=1-2*(tail+(2-v)*(1/Fmin(v)-1))/s
    U=I1=I0=Q(0)
    for j in range(steps):
        a=alpha+(beta-alpha)*j/steps
        b=alpha+(beta-alpha)*(j+1)/steps
        U+=up(1/(a*Fmin((sigma-b)/(2*alpha))))
        I1+=up(log_up((1-beta-a)/beta)/(a*(1-a)))
        a=beta+(Q(1,3)-beta)*j/steps
        I0+=up(log_up((1-2*a)/a)/(a*(1-a)))
    U*=(beta-alpha)/steps
    I1*=(beta-alpha)/steps
    I0*=(Q(1,3)-beta)/steps
    cost=(I1+2*I0)*alpha/(sigma*c)
    gap=lo-U/2-cost
    print('S/A lower, sum/A upper, I1, I0, switch cost, gap',
          *map(float,(lo,U,I1,I0,cost,gap)))
    assert lo>Q(979,1000)
    assert U<Q(1437,1000)
    assert cost<Q(2572,10000)
    assert gap>Q(4,1000)
    assert Q(979,1000)-Q(1437,2000)-Q(2572,10000)>Q(3,1000)
    assert Fmin(s/2)>Q(9,10)
    print('all interval assertions passed')


if __name__=='__main__':
    verify()
