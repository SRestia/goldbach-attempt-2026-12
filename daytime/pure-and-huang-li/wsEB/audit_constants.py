"""Rational endpoint checks for route_B.md and sieve_B.md.
No floating point. The analytic reductions and monotonicity are in the notes.
"""
from fractions import Fraction as F
from math import factorial, prod

SCALE = 10**28
B = 4*10**18
T = F('42.83')
COUNT = 0


def check(name, condition):
    global COUNT
    if not condition:
        raise ArithmeticError(name)
    COUNT += 1


def lower(x):
    return F(x*SCALE//1, SCALE)


def upper(x):
    return -lower(-x)


def reduced(x):
    # z in [0,1/3], bound the remaining odd series by a geometric sum.
    if not 1 <= x <= 2:
        raise ValueError(x)
    z = (x-1)/(x+1)
    v = sum(2*z**j/j for j in range(1, 62, 2))
    return lower(v), upper(v+2*z**63/(63*(1-z*z)))


L2, H2 = reduced(F(2))


def log_bounds(x):
    x = F(x)
    if x <= 0:
        raise ValueError(x)
    if x < 1:
        lo, hi = log_bounds(1/x)
        return -hi, -lo
    k = 0
    while x > 2:
        k += 1
        x /= 2
    a, b = reduced(x)
    return a+k*L2, b+k*H2


def lo(x):
    return log_bounds(x)[0]


def hi(x):
    return log_bounds(x)[1]


def exp_bounds(x):
    # Taylor remainder after degree 30 on [0,1] is at most 3/31!.
    x = F(x)
    if x < 0:
        a, b = exp_bounds(-x)
        return lower(1/b), upper(1/a)
    j = 0
    while x > 1:
        j += 1
        x /= 2
    v = sum(x**k/factorial(k) for k in range(31))
    a, b = lower(v), upper(v+F(3, factorial(31)))
    for _ in range(j):
        a, b = lower(a*a), upper(b*b)
    return a, b


def eh(x):
    return exp_bounds(x)[1]


def short_progressions():
    u = F('.0128')
    check('X threshold', lo(B) > T and hi(B) < 43)
    check('window', 128*(1-u/2) >= 127 and 64*43**2 < u*B)
    check('Q and frequency', F('.0004')+F(4,127)<F('.13')
          and F(8*43**2, B)+F(8,63)<F('.13') and F('.13')*eh(8)<42**2)
    check('Euler term', H2/4+(1+H2)/2 < F('1.1'))
    check('zeros', 2**3*eh(4*u) < F('1.31')**8)
    check('powers', hi(42/L2) < F('4.2'))
    # 7.93^2 < 63 and .11314^2 > .0128.
    check('power roots', F('7.93')**2 < 63 and F('.11314')**2 > u)
    err = (F('.10')+F(1,42**2))/F('7.93')+F('.75')*F('.11314')
    check('power norm', F(3,2)*err**2 < F('.121')**2)
    check('total norm', F('1.431')**2 < F('2.1'))
    check('pair totals', F(63,24)-F('2.1') > F(1,2)
          and F(127,48)-F('2.1')/2 > F(3,2))
    check('upper sieve', 7+L2-2*hi(42)>0 and 4*(F(1,42)+F(1,2))**2<F('1.1'))
    check('large prime tail', 4*43 < L2*83*lo(84))
    b = prod(1+(F(p,p-1)**4-1)/p for p in (3,5,7))
    check('fourth moment', b < F('3.41') and F('3.41')*eh(4*F(11,10)**5/18)<5
          and 2*(5+F(4,127))<16)
    check('proportion', (F('1.37')/(42*129))**4 * 70000**3 > 1)
    check('support', F(2*43,2*10**9)+8*H2<6*(1-F(4,B)))


def pointwise():
    s = lambda f: f(2)/2+f(3)/3+f(5)/5
    check('Chebyshev coefficient', s(lo)-hi(30)/30 > F('.921')
          and s(hi)-lo(30)/30 < F('.922'))
    y = 250000
    err = 5*(1+hi(y))/y
    check('Chebyshev errors', F('.921')-err>=F('.92')
          and F('1.2')*F('.922')+err*(1+hi(y)/lo(6)) < F('1.11'))
    v = lambda f: f(2)+f(3)/2+f(5)/4
    check('removed primes', v(lo)>F('1.644') and v(hi)<F('1.645'))
    check('fractional parts', F('1.11')*H2 < F('.770'))
    check('prime powers tail', 4*H2/1000+F('1.002')*(1+hi(1000))/1000<F('.012'))
    check('G', 1+F('1.644')-F('.770')-F('.012')-(1+hi(10**6))/10**6>F('1.81'))
    primes = (7,11,13,17,19,23,29,31,37,41,43,47)
    shift = sum(hi(p)/((p-1)*(p-2)) for p in primes)+47*(hi(47)+1)/(2*46*45)
    check('denominator shift', shift<F('.213') and F('1.81')-shift>F('1.5'))
    c = F(4,15)
    q = F('2.2')*c
    check('divisor integral', q-c*c+eh(-1-q+c*c)<F('.75'))
    l = T/4
    u = T/2
    pw = 6*H2/u**2+4*eh(-u/3)*(F(1,3)+1/u)+T/lo(7)*eh(-3*u/5)
    crt = 30*eh('1.2')*(c*c+F('.75')/l)**2*(F('3.1')*eh(-u)+2*pw)*l**2
    check('CRT', crt < F('4.703'))
    r = F('1.58')
    h = F('2.65')
    check('large a', h*r-r*r/2-(h*r*r-2*r**3/3)/u>F('2.75'))
    check('small a', F('.56')*(1-r/u)>5/l)
    check('cost', 4+2*H2+F(17,30)<F('5.953') and (L2-F('.21'))*l>F('3.71'))
    check('S0', eh('.4')*(F('1.2')/T+c/4)**2<F('.014'))
    check('count', F('.004')/(F('2.1')*1024*F('.014'))-F(2,10**15)>F(1,10000))
    check('J lower', sum(hi(p)/(p*(p-1)) for p in (2,3,5))+shift < 1)
    check('J upper', 2*H2-1+(1+hi(72))/72<F('.5') and T/10>hi(72))
    check('small cutoff', (2-2*H2/T)/3>F('.655'))
    rows = [
        ('.173','.44','.655','.75','.377','.555','.045'),
        ('.125','.53','.75','.90','.814','1.030','.033'),
        ('.10','.60','.90','1','1.033','1.434','.073')]
    for row in rows:
        a,b,u,v,h,m,e = map(F,row)
        check('penalty cutoff', (1-u)/2<=a and 3-(2-2*H2/T)/v<=h)
        main = 2*(lo(b/a)-(b-a)/u)-5*(1/a-1/u)/T
        error = 30*eh('1.2')*(F('1.6')+F('.072')*a*T)*(
            h*eh((2*a-1)*T)+2*eh((2*a+b-1)*T))
        check('penalty margin', main>m and error<e and h+e<m)


if __name__ == "__main__":
    short_progressions()
    pointwise()
    print(f"PASS rational_endpoint_checks={COUNT}")
