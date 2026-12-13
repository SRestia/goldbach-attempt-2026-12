"""Integer/rational upper bounds for r2_quadratic.md; no external tables."""
from fractions import Fraction as F
from math import factorial,isqrt

D = 1 << 100


def ceil_scaled(x):
    return -((-x.numerator*D)//x.denominator)


def root_floor(x,k):
    """Largest a with (a/D)^k <= x."""
    assert x >= 0
    T=x.numerator*D**k//x.denominator
    a,b=0,D+1
    assert T < b**k
    while b-a>1:
        h=(a+b)//2
        if h**k <= T:
            a=h
        else:
            b=h
    return F(a,D)


def atan_terms(x,n):
    return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))


def machin(n):
    return 16*atan_terms(F(1,5),n)-4*atan_terms(F(1,239),n+1)


PI_LO=F(3141592653589793,10**15)
PI_HI=PI_LO+F(1,10**15)
assert PI_LO < machin(18) < machin(19) < PI_HI


def lower_sinc(x):
    return 1-x**2/6+x**4/120-x**6/5040


def upper_cos(x):
    return 1-x**2/2+x**4/24-x**6/720+x**8/40320


def check_J(k,M):
    theta=F(4,k)
    J=0
    w=F(0)
    for j in range(1,M+1):
        v=1-F(M-j,M)**4
        R=(root_floor(((1+v)/2)**4,k)+F(1,D)-root_floor(((1-v)/2)**4,k))/v
        J+=ceil_scaled(R**k * (v**(k-2)-w**(k-2))/(k-2))
        w=v
    J=F(J,D)
    x=PI_LO*theta/2
    assert x<1
    s=x*lower_sinc(x)
    T=F(8*16,6)/(PI_LO*factorial(k))**2 * (PI_HI/(theta*s))**k * J
    a=isqrt(T.numerator*D**2//T.denominator)+1
    assert F(a,D)**2 > T
    return F(a,D)


def tail():
    odd=27
    small=(F(2,1)/PI_LO * F(2**odd,factorial(odd)*(odd-2)) /
           (1-F(4,(odd+1)*(odd+2))))
    # exp(pi) < 24
    assert sum(PI_HI**k/factorial(k) for k in range(20))+2*PI_HI**20/factorial(20)<24
    large=24/PI_LO*(2/PI_LO)**odd/(1-(2/PI_LO)**2)
    return small+large


def signed7(M=1000):
    u=0
    for i in range(M):
        a=PI_LO*i/(2*M)
        b=PI_HI*(i+1)/(2*M)
        assert lower_sinc(b)>0 and upper_cos(a)>0
        u+=ceil_scaled(b**4*upper_cos(a)/lower_sinc(b)**3)
    return F(128,factorial(7)*M)*F(u,D)


def check():
    total=F(0)
    for k in range(7,26,2):
        x=check_J(k,100)
        print(k,"<",float(x))
        total+=x
    print("partial",float(total),"tail",float(tail()))
    total+=tail()
    abs_bound=F(1343,10000)
    assert total<abs_bound
    signed=signed7()
    print("absolute",float(total),"signed",float(signed))
    assert signed<F(17,1000)
    # ln 2 = 2 atanh(1/3)
    LOG2=sum(F(2,(2*i+1)*3**(2*i+1)) for i in range(15))+F(3,31*3**31)
    beta=4*LOG2-PI_LO**2/6
    print("beta3",float(beta))
    bound=4-F(7,6)*(2+beta)-2*(abs_bound+F(17,1000))
    print("lower coefficient from rounded bounds",float(bound))
    assert bound>F(48,1000)


if __name__=="__main__":
    check()
