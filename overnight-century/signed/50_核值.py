from fractions import Fraction as F
import math
a=F(1,7)
def lower_log(t):
    v=(t-1)/(t+1)
    return 2*sum(v**(2*j+1)/(2*j+1) for j in range(8))
def R(x):
    return min(F(1,2),1-a-x)/max(a,F(1,2)-x)
K=256
S=0
for j in range(5*K):
    x=F(2*K+j,14*K)
    y=x+F(1,14*K)
    S+=int(10**8*lower_log(R(x if j<3*K else y))/(y*(1-y)))
A3twice=F(2*S,3*14*K*10**8)
w=(F(3,5),F(1,2),F(1,3))
prob=1-24*F(1,4)**3/(6*math.prod(w))*(1-F(1,16)*sum(1/t for t in w))
b5=F(5**5,120*24)*(1-5*a)**4*prob
print('K',K,'S',S,'A3twice >=',A3twice,float(A3twice))
print('prob >=',prob,'B5 >=',b5,float(b5))
print('6B5 + A3twice >=',6*b5+A3twice,float(6*b5+A3twice))
print('delta <=',F(1,6)*(1-A3twice),float(F(1,6)*(1-A3twice)))
print('log2 >=',lower_log(F(2)))
assert A3twice>F(975,1000)
assert 6*b5+A3twice>1
assert lower_log(F(2))>F(2,3)
