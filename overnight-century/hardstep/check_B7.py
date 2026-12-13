"""独立 Arb 核算 B7 的常数。用积分的指数矩递推。"""
from flint import arb, ctx
from math import factorial
ctx.prec=180
pi = arb.pi()
# tail: sum_{n>K} 2 log n /(4n^2-1) <= 2/(4-1/K^2) integral_K^inf log x/x^2 dx
K = 10000
C = sum(2*arb(n).log()/(4*n*n-1) for n in range(2,K+1)) + 2*(1+arb(K).log())/K/(4-arb(1)/K**2)
D = 2-pi**2/6
print("C upper",C,"D",D)
assert C<arb('0.478') and D<arb('0.356')
def tail_bound(r,C,D):
    # Integral K_{j,k}=int_0^inf exp(-(r+2k)w) (w+C)^j dw
    K = {}
    for k in range(60):
        v = r+2*k
        K[0,k] = arb(1)/v
        for j in range(1,60):
            K[j,k]=(C**j+j*K[j-1,k])/v
    B = arb(0)
    for j in range(r+5,r+55,2):
        s = sum(D**k*K[j-k,k]/(arb(factorial(k))*factorial(j-k)) for k in range(j+1))
        B += (4/pi)**j*s + arb(1)/(factorial(j)*(j-r))
    j0=r+55
    a=4/(pi*r)
    B += arb(r).exp()/r*a**j0/(1-a*a)+arb(2)/(factorial(j0)*(j0-r))
    return B*2**r*r/pi
for r,upper in [(2,'0.239'),(3,'0.0145'),(4,'0.001468'),(5,'0.000174')]:
    b=tail_bound(r,arb('0.478'),arb('0.356'))
    assert b<arb(upper)
    print('B',r,b)
i3 = 4*arb(2).log()-pi**2/6
i5 = pi**4/120+3*arb(3).zeta()-2*pi**2*arb(2).log()/3
itail = 1-i3-i5
print("I3",i3,"I5",i5,"signed tail",itail)
assert itail<arb('0.0154')
b2=tail_bound(2,C,D)
const=4-2*(b2+itail)
print("B2 sharpened",b2,"constant",const)
assert const > arb('3.4912')

