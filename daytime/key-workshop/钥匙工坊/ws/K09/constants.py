"""Rational checks on limiting margins, not a proof of the distribution input."""
from fractions import Fraction as F
from math import factorial

def log_bounds(x):
    t=(x-1)/(x+1)
    assert 0<=t<1
    s=sum(2*t**k/k for k in range(1,42,2))
    return s,s+2*t**43/(43*(1-t*t))

a,b,d=F(6,25),F(249,500),F(49,100)
assert log_bounds(F(7,4))[1]<F(4,7)
assert log_bounds(F(3))[0]*4>F('4.3944')
assert log_bounds(F(13,12))[0]*4>F('.3201')
# BJS Thm 6 s->4,25/12. h(s)<=exp(-2) and exp(-gamma)<1.
for cutoff,ratio,goal in [(F(1,8),F(3),F('4.39')),(a,F(13,12),F('.31'))]:
    s=F(1,2)/cutoff
    assert 4*log_bounds(ratio)[0]-F(107,100000)/cutoff*(
        3/s/sum((s-2)**k/factorial(k) for k in range(9)) if s>3 else 1)>goal
tail=2/d**2*2*log_bounds((1-b)/b)[1]
four=2/d**2*(1-4*a)**3/(144*a**5)
assert tail<F('.134') and four<F('.0047')
assert 2*four<F('.31')/16
base=8*F(4,7)-1+(F(4,7)/a-1)/8
assert base<F('3.745')
assert base+F(3,8)+F(9,8)*F('.134')<F('4.39')
assert base+F(3,8)<F('4.39')-2*F('.134')
print("OK",float(base),float(tail),float(four))
