"""以有理数验证 signed 07 的三个积分上界。"""
from fractions import Fraction as F

D, C, B, H = map(F, ("0.13","0.06","0.328","0.5"))

def log_bounds(t):
    u = (t - 1) / (t + 1)
    assert 0 <= u < 1
    s = 2 * sum(u**(2*i+1)/(2*i+1) for i in range(40))
    return s, s + 2*u**81/(81*(1-u*u))

def upper_large(a, d):
    # integral a to 1/2 of (x-d)/x/(1-x)
    return -d*log_bounds(H/a)[0]+(1-d)*log_bounds((1-a)/(1-H))[1]

def upper_triple(a,b,d,sign):
    # integral a to b of sign*(x-d)*(-log(1-2x))/x/(1-x)
    assert 0 <= a < b < H and 0 <= d < H
    assert min(sign*(a-d),sign*(b-d)) >= 0
    s = m = F()
    for n in range(1,81):
        m += F(2**n,n)
        s += m * sign*((b**(n+1)-a**(n+1))/(n+1)-d*(b**n-a**n)/n)
    return s + 4*(2*b)**80/(1-2*b)

zero = F()
U = 2/(1-3*D)*(upper_large(D,D)+upper_triple(zero,D,D,-1))
A = 2/(1-3*C)*(upper_large(B,C)+upper_triple(zero,C,C,-1))
M = 2/(1-3*C)*upper_triple(C,B,C,1)
for name, t in (("U",U),("A+",A),("A-",M),("loss",U*A+M)):
    print(name, "<", (t*10**10).__ceil__()+1, "/10^10")
assert U < F("1.067") and A < F("0.6254") and M < F("0.3226")
assert 1 - U*A - M > F("0.0102")
print("Verified lower constant > 0.0102.")
