"""signed 11。积分只用有理区间上界。"""
from fractions import Fraction as F

def log_upper(x):
    r=(x-1)/(x+1)
    assert 0<=r<1
    return 2*sum(r**(2*j+1)/(2*j+1) for j in range(25))+2*r**51/(51*(1-r*r))

def check(a,minimum):
    n=64
    h=a/n
    den=[F()]
    for s in range(3*n):
        u=1-s*h
        val=F()
        if u>a:
            val=(1+max(0,u-2*a)/a+max(0,u-3*a)**2/(4*a*a))/max(a,u-3*h)
        den.append(den[-1]+val)
    extra=F()
    for i in range(n):
        x=(i+1)*h
        for j in range(n):
            y=(j+1)*h
            f=(2-x-y)/((1-x-y)*(1-x)*(1-y))
            extra+=f*(den[i+j+n]-den[i+j])
    extra*=h**3/2
    mass=log_upper((1-a)/a)+(1-3*a)**2/(12*a**3)+extra
    t=F("0.49")
    c=1-log_upper(1/(1-a))+(1-a)*(1/t-(t-a)/(a*(1-t+a)))
    margin=c*(1-mass)
    def high(y):
        return (y*10**8).__ceil__()+1
    def low(y):
        return (y*10**8).__floor__()-1
    print("a =",a,"all bounds below are scaled by 10^8")
    print("extra <",high(extra),"mass <",high(mass),"c >",low(c),"margin >",low(margin))
    assert 0<mass<1 and c>0 and margin>minimum

check(F(3,10),F(".036"))
check(F(1,3),F(".295"))
