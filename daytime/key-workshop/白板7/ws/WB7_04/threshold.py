"""Rational enclosure of the transition. Run with OMP_NUM_THREADS=1, python -B."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
from fractions import Fraction as F


# All numerics in the enclosure use integers / rationals, including the logs.
S = 10**28
NC = (41, 216, 27, 272, 27, 216, 41)
assert all(sum(F(w, 840) * F(i, 6)**j for i, w in enumerate(NC))
           == F(1, j + 1) for j in range(8))


def scaled_log(q):
    """Return floor approximations, in units of 1/S, using 100 atanh terms."""
    a, b = q.numerator, q.denominator
    c, d = a - b, a + b
    assert 0 <= 4*c <= 3*d
    power = S*c//d
    cc, dd = c*c, d*d
    total = 0
    for odd in range(1, 201, 2):
        total += power//odd
        power = power*cc//dd
    return 2*total


def nodes(n):
    for i in range(6*n + 1):
        yield F(i, 6*n), NC[i % 6] * (2 if 0 < i < 6*n and i % 6 == 0 else 1)


def polynomial_tail(width, radius, panels, M):
    r = width / (2*radius*panels)
    return 2*width*M*r**8/(1-r)


def enclosure(t):
    assert F(568, 1000) <= t <= F(569, 1000)
    u, l = 1-t, 2*t-1
    n, k = 1024, 32
    one = two = three = 0

    def B(x):
        return F(scaled_log(u*(u+x)/(t*(t-x))), S)

    for s, w in nodes(n):
        x = l+(u-l)*s
        one += w*(S*B(x)//(x*(1-x)))
        x = l+(u/2-l)*s
        c = scaled_log((u-x)*(1-2*x)/(t*x))
        two += w*(2*B(x)*c//(x*(1-x)))
    delta = u/3-l
    grid = list(nodes(k))
    for s, w in grid:
        x = l+delta*s
        length = (u-3*x)/2
        factor = 2*delta*length*B(x)/x
        for z, v in grid:
            y = x+length*z
            c = scaled_log((u-x-y)*(1-x-2*y)/(t*y))
            three += w*v*(factor*c//(y*(1-x-y)))
    parts = ((u-l)*one/(840*n*S), (u/2-l)*two/(840*n*S),
             F(three, (840*k)**2*S))
    # All disk and evaluation bounds are explained in the report.
    logerr = F(800, S)+2*F(3, 4)**201/(201*(1-F(3, 4)**2))
    assert logerr < F(1, 10**22)
    err = (2*polynomial_tail(F(3, 10), F(1, 32), n, 20000)
           + 2*polynomial_tail(F(1), F(1), k, 100)
           + F(1, 10**15))
    assert err < F(2, 10**12)
    return parts, err


def decimal_bracket(lo, hi, digits=14):
    def decimal(i):
        a, b = divmod(i, 10**digits)
        return f"{a}.{b:0{digits}d}"
    return (decimal(lo*10**digits//1), decimal(-((-hi)*10**digits//1)))


def pool_bound():
    def upper(q):
        return F(scaled_log(q), S)+F(1, 10**22)
    a, b = F(135, 1000), F(433, 1000)
    part1 = upper(b*(1-a)/((1-b)*a))
    step = (b/2-a)/8
    part2 = sum(step*upper((b-x)*(1-2*x)/((1-b)*x))/(x*(1-x))
                for x in (a+j*step for j in range(8)))
    part3 = (b-3*a)**3/(36*(1-b)*a**3)
    assert part1+part2+part3 < F(1949, 1000)
    print("Pool bound < 1.949. Parts bounded above by:",
          *(decimal_bracket(x, x, 8)[1] for x in (part1, part2, part3)))


if __name__ == "__main__":
    pool_bound()
    for s, side in (("0.56856041498", 1), ("0.56856041499", -1)):
        pieces, error = enclosure(F(s))
        mid = sum(pieces)
        print(s, "C in", decimal_bracket(mid-error, mid+error))
        print("  Approximate parts:", " ".join(f"{float(v):.15f}" for v in pieces))
        assert (mid-1)*side > error
    print("Rational comparisons passed.")
