"""Independent rational midpoint certificate for main 09, plus improved J5."""
from fractions import Fraction as Q
from math import factorial, comb

C=10**13
def up(v):
    return -((-v.numerator*C)//v.denominator)
def log_upper(y):
    z=1-1/y
    assert 0<=z<=Q(1,2)
    # -log(1-z) to order 24 plus geometric tail.
    p=z
    ticks=0
    for j in range(1,25):
        ticks+=up(p/j)
        p*=z
    return Q(ticks+up(Q(1,25*2**24)),C)
def J3(a):
    # Composite midpoint, |f''|<10000.
    steps=512
    ticks=0
    for lo,hi in [(a,Q(1,4)),(Q(1,4),Q(1,3))]:
        h=(hi-lo)/steps
        ticks+=up(10000*h*h*(hi-lo)/24)
        for j in range(steps):
            x=lo+h*Q(2*j+1,2)
            b=max(x,Q(1,2)-x)
            ticks+=up(2*h*log_upper((1-x-b)/b)/(x*(1-x)))
    return Q(ticks,C)
def J5old(a):
    return 18*(1-5*a)**4/(24*120*a**4*(1-4*a))
def J5(a):
    if a>=Q(1,5):
        return Q(0)
    c=1-5*a
    prodmin=a**4*(1-4*a)
    prodmax=Q(1,5)**5
    prodmean=sum(a**(5-k)*c**k*comb(5,k)*24/factorial(4+k)
                 for k in range(6))
    reciprocal=(prodmin+prodmax-prodmean)/(prodmin*prodmax)
    assert prodmin<=prodmean<=prodmax
    tail=max(0,1-(Q(1,2)-2*a)/c)
    EM=10*tail**3*(4-3*tail)
    P4=Q(20,3)*tail**4
    return c**4*(18*reciprocal-6*3456*EM+8*P4/prodmin)/(24*120)


for a,mark in [(Q(31,200),17),(Q(4,25),76),(Q(1,6),139),(Q(1,5),361),
               (Q(303,2000),None),(Q(19,125),None),(Q(153,1000),None)]:
    v=J3(a)
    original=1-v-J5old(a)
    better=1-v-J5(a)
    if mark is not None:
        assert original>Q(mark,1000)
    assert better>0
    print(a, "J3 upper",v,"original lower 1e-6",original*10**6//1,
          "improved lower 1e-6",better*10**6//1)

