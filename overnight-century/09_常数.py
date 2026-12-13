"""Rational upper bounds for the omitted rough layers in Century 09."""
from fractions import Fraction as F

def upper_log(z):
    t = (z-1)/(z+1)
    assert 0 <= t <= F(1,3)
    return 2*sum(t**j/j for j in range(1,16,2))+2*t**17/(17*(1-t*t))

def triple(a, steps=2048):
    C = 10**12
    total = 0
    for left, right, rising in [(a,F(1,4),True),(F(1,4),F(1,3),False)]:
        h = (right-left)/steps
        for j in range(steps):
            x = left+j*h
            y = 1/(1-2*(x+h)) if rising else (1-2*x)/x
            term = 2*h*upper_log(y)/(x*(1-x))
            total -= (-C*term)//1
    return F(total,C)

for a,keep in [(F(31,200),17),(F(4,25),76),(F(1,6),139),(F(1,5),361)]:
    v = triple(a)
    w = 18*(1-5*a)**4/(24*120*a**4*(1-4*a))
    print(a, "triple upper",v,"five upper", w,"retained >",F(keep,1000),"margin",float(1-v-w-F(keep,1000)))
    assert 1-v-w>F(keep,1000)

