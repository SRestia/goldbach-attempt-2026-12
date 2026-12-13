"""CHLD8: exact exponent margins and finite algebra tests. Python standard library."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd, prod


def show(name, value, expected):
    assert value == F(expected), (name, value, expected)
    print(f"{name:32s} {value!s:>10} = {expected}")


def margins():
    u, v, h, z0, z1, q0, q1, e = map(F, (
        '.062', '.4375', '.515', '.485', '.545', '.456', '.51', '.0001'))
    # Vertices of the closure in (log_N ell, log_N d).
    corners = [(v, u), (v, h-v), (h-u, u)]
    hi = lambda f: max(f(r,s) for r,s in corners)
    lo = lambda f: min(f(r,s) for r,s in corners)
    power = hi(lambda r,s: 7*r+12*s)
    lower = hi(lambda r,s: r+2*(r+s)-1+e)
    upper = lo(lambda r,s: 1-e-r)
    show('UV', u+v, '0.4995')
    show('short terms exponent', max(v,F('0.5')+max(u+v,q1/2)), '0.9995')
    show('Q1 max', h-u, '0.453')
    show('Q2 max', h-v, '0.0775')
    show('delta min', u+v-F('0.5'), '-0.0005')
    show('delta max', h-F('0.5'), '0.015')
    show('induced product gap', (4-10*e)/7-h, '197/3500')
    show('Q1 gap below 1/2-e', F('0.5')-e-h+u, '0.0469')
    show('power max', power, '3.9925')
    show('5.3 power gap', 4-10*e-power, '0.0065')
    show('Z lower max', lower, '0.4831')
    show('Z upper min', upper, '0.5469')
    show('Z left gap', z0-lower, '0.0019')
    show('Z right gap', upper-z1, '0.0019')
    show('M min', 1-z1, '0.455')
    show('M max', 1-z0, '0.515')
    show('k left gap', 1-q1-z0, '0.005')
    show('k right gap', z1-1+q0, '0.001')
    show('direct Z left gap', 1-q1-lower, '0.0069')
    show('direct Z right gap', upper-1+q0, '0.0029')
    show('13.2 power gap', 4-21*e-power, '0.0054')
    show('13.2 upper gap', upper-6*e-z1, '0.0013')
    show('13.1 power gap', 2-10*e-power/2, '0.00275')
    show('13.1 upper gap', upper-5*e-z1, '0.0014')
    show('completion scale before R0', lo(lambda r,s:r+2*s)-z1, '0.0165')
    show('Z / Q1 minimum exponent', z0-h+u, '0.032')
    show('mean exponent', 1-u/2, '0.969')


@lru_cache(None)
def fac(n):
    a, p = [], 2
    while p*p <= n:
        while n % p == 0:
            a.append(p)
            n //= p
        p += 1
    return tuple(a+[n]) if n > 1 else tuple(a)


def mu(n):
    f = fac(n)
    return (-1)**len(f) if len(set(f)) == len(f) else 0


@lru_cache(None)
def div(n):
    return tuple(i for i in range(1, n+1) if not n % i)


def phi(n):
    return sum(gcd(n,j) == 1 for j in range(1,n+1))


def selection():
    # Test reconstructed local conditions on *all* a,w, including overlaps.
    cases = hits = repeated = 0
    for k, (low, high, cut) in product(range(1,2501), [(3,10,3),(9,50,5),(15,111,7)]):
        cases += 1
        feasible = [a for a in div(k) if low <= a <= high]
        ok = bool(mu(k) and feasible)
        hits += ok
        out = []
        for a in feasible:
            w = k//a
            if not mu(a)*mu(w):
                continue
            repeated += gcd(a,w) > 1
            left, right = ([p for p in fac(x) if p <= cut] for x in (a,w))
            if max(left,default=1) >= min(right,default=cut+1):
                continue
            if left and a//max(left) >= low:
                continue
            big = sorted((p,side) for side,x in enumerate((a,w)) for p in fac(x) if p > cut)
            if any(big[i][0] >= big[i+1][0] for i in range(len(big)-1)):
                continue
            t = prod(left+right)
            for mask in range(1<<len(big)):
                b = prod(p for i,(p,_) in enumerate(big) if (mask>>i)&1)
                if b <= high and b*t >= low:
                    if b == a//prod(left):
                        out.append(a)
                    break
        assert len(out) == int(ok), (k,low,high,out)
        if ok:
            assert mu(out[0])*mu(k//out[0]) == mu(k)
    print(f"selection: {cases} windows, {hits} unique, {repeated} locally squarefree overlapping splits tested")


def identities():
    c = j = t = 0
    for q,k in product(range(1,101), repeat=2):
        for a in div(k):
            w = k//a
            sieved = sum(mu(s)*sum(mu(r) for r in div(s) if gcd(r,a)==gcd(r,w)==1)
                         for s in div(q) if mu(s))
            assert mu(q*k) == mu(q)*mu(k)*sieved
            assert sieved == int(gcd(q,k)==1)
            c += 1
    for d,ell in product(range(1,81), repeat=2):
        assert F(1,phi(d*ell)) == sum(F(mu(v)**2,phi(v)) for v in div(d)
                                      if gcd(v,ell)==1)/(d*phi(ell))
        j += 1
    for N in range(10,151,2):
        for q in range(1,N):
            if gcd(q,N) != 1:
                continue
            for k in range(1,(N-1)//q+1):
                n = N-q*k
                for y in (0,n-1,n,N-1):
                    assert (1 <= n <= y) == ((N-y+q-1)//q <= k <= (N-1)//q)
                    t += 1
                for alpha in (F(q),F(2*q-1,2),F(2*q+1,2)):
                    cutoff = N-alpha*k
                    assert (q > alpha) == (n <= (cutoff.numerator-1)//cutoff.denominator)
    print(f"identities: {c} coprimality, {j} totient, {t} independent y, {3*t//4} strict cutoff")


if __name__ == '__main__':
    margins()
    selection()
    identities()
