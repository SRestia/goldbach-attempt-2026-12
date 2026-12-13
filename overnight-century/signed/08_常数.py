"""用正项级数给 signed 08 的常数作有理数下界。"""
from fractions import Fraction as F
n0=80
b=F(1,3)
m=j=F()
for n in range(1,n0+1):
    m+=F(2**n,n)
    j+=m*b**n/n
j+=4*b*(2*b)**n0/(1-2*b)
total_lower=2*sum(F(1,(2*n+1)**2) for n in range(100))
total_lower+=F(1,201)  # 积分下界
v=j-total_lower/3
log2=2*sum(b**(2*n+1)/(2*n+1) for n in range(40))+2*b**81/(81*(1-b*b))
margin=1-F("1.066579859")*log2-v
print("V <", (v*10**10).__ceil__()+1,"/10^10")
print("margin >", (margin*10**10).__floor__()-1, "/10^10")
assert margin>F("0.0525")
