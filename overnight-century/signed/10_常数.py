"""有理数核查 signed 10 的主项。"""
from fractions import Fraction as F

def log_bounds(x):
    t=(x-1)/(x+1)
    l=2*sum(t**(2*j+1)/(2*j+1) for j in range(32))
    return l,l+2*t**65/(65*(1-t*t))

I=F()
for j in range(25):
    for k in range(1,22):
        I+=F(2,3)**(j+1)*F((-1)**(k-1),k)*F(1,2)**(j+k+1)/(j+k+1)/2
I+=F(1,4)*F(1,3)**25
m=(2+log_bounds(F(5,4))[0])*(1-log_bounds(F(5,2))[1]-I)
print("margin >", (m*10**10).__floor__()-1, "/10^10")
assert m>F("0.082")
