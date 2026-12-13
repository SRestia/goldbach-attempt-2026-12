"""仅以有理数核对 31 的小数截口。"""
from fractions import Fraction as F
from math import factorial


def exp_minus(x):
    """给定非负有理数 x，对 exp(-x) 用 Taylor 余项的符号夹住。"""
    hi = sum((-x) ** j / factorial(j) for j in range(41))
    return hi - x**41 / factorial(41), hi


def log_hi(x):
    y = (x - 1) / (x + 1)
    assert 0 <= y < 1
    return 2 * (sum(y ** (2*j+1) / (2*j+1) for j in range(12))
                + y**25 / (25 * (1 - y*y)))


integral = sum(F((-1)**(i+1), i*factorial(i)) for i in range(1, 8))
midpoints = [1 + F(2*i+1, 4) for i in range(8)]
mid = sum(exp_minus(x)[0] / (2*x) for x in midpoints)
assert integral < F('.797') and mid > F('.210')
assert exp_minus(F('.587'))[0] > F(1, 1)/F('1.8')
print('Euler integrals', float(integral), float(mid))
rankin = (sum(F(2**i, i*factorial(i)) for i in range(1, 11))
          + F(2**11, 11*factorial(11))/(1-F(2,12)))
assert rankin < F('3.69')
for z, cap in [(F('1.3'), F('.542')), (F(2), F('.187'))]:
    assert F('1.8') - (2*z-1-z*log_hi(z)) < cap
print('Rankin integral', float(rankin))
for index, z in [(3,F('1.3')), (4,F('2')), (5,F('4'))]:
    r = F(643,181)*(index-1)-1
    assert r/2 > z and (r/2-z)**2 > r/2
assert (F(1,2)-F('1.4')*F(181,643))**2 > 1/(8*r)
tail = (24*F('.181')/2*F('.542') + 32*F('.181')/3*F('.187')
        + 64*F('.181')/4*F('1.8')*exp_minus(F('4.31'))[1]
          / (1-2*exp_minus(F('2.8'))[1]))
assert tail < F('1.619')
harm = (8*F('.4975')+F('1.619'))/F('.9979')-8*F('.497')
assert harm < F('1.64')
print('Smooth tail and harmonic excess', float(tail), float(harm))
delta = 12*F(3,2)**11/factorial(11)/(1-F(9,4*12*13))
assert delta < F('.000027')
excess = (8*F('.497')+F('1.64'))/(1-delta)-8*F('.497')
assert excess < F('1.65')
print('d10 and full excess', float(delta), float(excess))
