"""B7 的有理上界。只用整数与 Fraction，输出小数用于阅读。"""
from fractions import Fraction as Q
from math import factorial as fact
p=Q(314159,100000)
def log_up(x):
    if x>2:
        return log_up(Q(x,2))+log_up(2)
    z=Q(x-1,x+1)
    assert 0<=z<=Q(1,3)
    return sum(2*z**(2*k+1)/(2*k+1) for k in range(15))+2*z**31/31/(1-z*z)
def up(x,S=10**12):
    return Q(int(x*S)+1,S)
K=100
c0=sum(up(2*log_up(n)/(4*n*n-1)) for n in range(1,K+1))
c0+=2/(4-Q(1,(K+1)**2))*(1+log_up(K))/K
C=Q(478,1000)
D=Q(356,1000)
print("C∞ upper bound",up(c0),float(up(c0)))
assert c0<C
assert 2-p*p/6<D
def q(r,j):
    s=sum(D**k/fact(k)/(r+2*k)**(j-k+1)*sum(((r+2*k)*C)**l/fact(l) for l in range(j-k+1)) for k in range(j+1))
    return 2**r*r/p*((4/p)**j*s+Q(1,fact(j)*(j-r)))
def tail(r):
    j0=r+5
    j1=r+25
    tot=sum(q(r,j) for j in range(j0,j1,2))
    a=4/(p*r)
    tot+=2**r/p*(3**r*a**j1/(1-a*a)+Q(2*r,fact(j1)*(j1-r)))
    return up(tot)
for r in range(2,10):
    t=tail(r)
    print("r",r,"absolute profile tail upper",t,float(t),"fourfold bound",float(4*t))
assert tail(2)<Q(239,1000)
assert tail(3)<Q(145,10000)
assert tail(5)<Q(174,10**6)
ln2=log_up(2)
pi_hi=Q(314160,100000)
zeta3_low=sum(Q(1,i**3) for i in range(1,101))
I_tail2_hi=1-4*Q(693147,10**6)+pi_hi**2/6-p**4/120-3*zeta3_low+2*pi_hi**2*ln2/3
print("signed r=2 profile tail upper",up(I_tail2_hi),float(up(I_tail2_hi)))
assert I_tail2_hi<Q(154,10000)

