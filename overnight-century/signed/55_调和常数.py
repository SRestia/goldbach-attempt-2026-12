# Century signed 55. All comparisons use exact rational arithmetic.
from fractions import Fraction as F
from math import factorial

SCALE = 10**8
NMAX = 329

def upper(i):
    x = F(1, 2*i+1)
    y = SCALE * (2*x + 2*x**3/(3*(1-x*x)))
    return -(-y.numerator // y.denominator)

small = [(i,upper(i)) for i in range(1,165)]
large = [(i,upper(i)) for i in range(165,329)]

def step(v,weights):
    result = [0]*(NMAX+1)
    for i,c in weights:
        for j in range(NMAX+1-i):
            result[i+j] += c*v[j]
    return result

Z = F(0)
v = [1]+[0]*NMAX
for j in range(21):
    bare = sum(v[111-j:])
    big = sum(step(v,large))
    Z += F(SCALE * bare + big, SCALE**(j+1) * factorial(j) * (j+1)**2)
    v = step(v,small)

tail = F(1694,1000)*F(5107,1000)**21*F(4,3)/(factorial(21)*22**2)
print("j<=20",float(Z),"tail",float(tail),"total",float(Z+tail))
assert Z+tail < F(594,100)

# log(6/5) lower bound and resulting constants.
log_lower = 2*F(1,11)+F(2,3)*F(1,11)**3
for d,t in [(180,F(1,2000)),(200,F(9,1000))]:
    b = log_lower-F(1,10000)-t
    assert b>0 and b*b > F(594,100*d)
    print("D<=S^2/"+str(d),"gives lower bound",float(t),"times S")

