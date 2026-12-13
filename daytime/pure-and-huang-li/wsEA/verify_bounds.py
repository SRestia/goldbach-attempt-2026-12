"""Exact rational checks for the numerical bounds in route_A.md.

Run with Python 3 and assertions enabled. No data files or network needed.
"""
from fractions import Fraction as F
from math import isqrt, prod


def primes_up_to(n):
    mark = bytearray([1]) * (n + 1)
    for p in range(2, isqrt(n) + 1):
        if mark[p]:
            mark[p*p:n+1:p] = bytes(1 + (n - p*p)//p)
    return [p for p in range(2, n + 1) if mark[p]]


def log_unit(a, b):
    # 1 <= a/b <= 2. Bound log(a/b) by the first 19 atanh terms
    # rounded down at scale S, plus rounding loss and a geometric tail.
    assert b <= a <= 2*b
    u, v = a - b, a + b
    c, d, total = u, v, 0
    for j in range(19):
        total += (2*S*c)//((2*j+1)*d)
        c *= u*u
        d *= v*v
    return F(total, S), F(total+19, S)+F(9, 4*39*3**39)


S = 10**24
LOG2 = log_unit(2, 1)


def log_bounds(x):
    x = F(x)
    assert x >= 1
    a, b = x.numerator, x.denominator
    k = max(0, a.bit_length() - b.bit_length())
    if b << k > a:
        k -= 1
    lo, hi = log_unit(a, b << k)
    return lo+k*LOG2[0], hi+k*LOG2[1]


def exp_lower(x):
    # Only used for x >= 0 in denominators or elementary comparisons.
    assert x >= 0
    term = total = F(1)
    for j in range(1, 241):
        term *= F(x)/j
        total += term
    return total


def up(x, digits=6):
    d = 10**digits
    a = -(-x.numerator*d//x.denominator)
    return f"{a//d}.{a%d:0{digits}d}"


def round_out(x, upper):
    n = x.numerator*S
    d = x.denominator
    return F(-(-n//d) if upper else n//d, S)


def check_prime_sums():
    # A(t), H(t), their differences from sum log p/(p-1), and sum b(p).
    au = al = hu = da = dh = bu = F(0)
    gap_a = gap_h = F(0)
    for p in odd:
        lo, hi = logs[p]
        b = F(p, (p-1)**2)
        au += round_out(b*hi, True)
        al += round_out(b*lo, False)
        hu += round_out(hi/(p-2), True)
        da += round_out(hi/(p-1)**2, True)
        dh += round_out(hi/((p-2)*(p-1)), True)
        bu += round_out(b, True)
        gap_a = max(gap_a, au-lo)
        gap_h = max(gap_h, hu-lo)
    assert gap_a <= F(".30") and gap_h <= F(".65")
    lo, hi = log_bounds(X)
    tail = 2*(hi+1)/X
    assert da+tail < F(".54") and dh+tail < F(".87")
    # Tail beyond x in the factorial comparison, x>=X, sqrt(x)>=316.
    lg316 = log_bounds(316)[1]
    extra = (1+hi)/(X-1) + 4*LOG2[1]/316 + 2*(1+lg316)/315
    assert LOG2[1]-1 + 2/F(X) + extra < F("-.25")
    fconst = bu - al/hi - log_bounds(lo)[0] + F(".30")/lo
    assert fconst < F("-.47")
    print("Odd primes through", X, len(odd))
    print("A-t, H-t upper bounds on finite part", up(gap_a), up(gap_h))
    print("Differences incl tails", up(da+tail), up(dh+tail))
    print("F(T)-log(T) is at most -"+str((-fconst*10**6)//1)+"/1000000")


def check_misc():
    assert log_bounds(4*10**18)[0] > F("42.8")
    assert F("42.8")/exp_lower(F("42.8")/12) < 2
    assert F(15**2)/exp_lower(F(15, 2)) + 4*LOG2[1] < 4
    l3 = logs[3][0]
    assert log_bounds(F("4.5")*l3)[0] > 1+F(".65")/l3
    assert 2*LOG2[1] < F("1.39")
    assert F("1.70") > 1+LOG2[1]


def err(L, delta, ratio):
    # ratio bounds the absolute coefficient sum divided by E[W].
    # In the last row absorb exp(2Z) in the exponents directly.
    t = delta*L
    shift = F(".14")*L if L == 260 else 0
    mult = 6*L*ratio
    ap = mult*(3/exp_lower(L/2-shift) +
               4/t**2/exp_lower(L/2-t-shift) +
               3/exp_lower(L/4-shift))
    tail = mult/exp_lower(L/4-shift)
    return ap, tail


def check_table():
    print("L0 L1 k delta | main AP tail total (upper bounds)")
    for l0, l1, k, delta in [
        ("42.8", 70, 2, ".37"), ("70", 120, 6, ".38"),
        ("120", 190, 10, ".40"), ("190", 260, 17, ".40")
    ]:
        L, d = F(l0), F(delta)
        small = odd[:k]
        assert sum(logs[r][1] for r in small) < L/2
        v = prod(F(r-2, r-1) for r in small)
        t0, t1 = L*d, l1*d
        assert t0 >= 15 and t0 > log_bounds(X)[1]
        assert sum(F(r,(r-1)**2)*logs[r][1] for r in small) < t0
        cost = 1/d+log_bounds(t1)[1]-F(".47")-sum(
            F(r, (r-1)**2)*(1-logs[r][1]/t1) for r in small)
        ap, tail = err(L,d,2**k/v)
        print(l0, l1, k, delta, *(up(e) for e in (cost,ap,tail,cost+ap+tail)))
        assert cost+ap+tail < F("4.9")
        assert v > F(".17")
    L = F(260)
    d, z = F(".33"), F(".07")*L
    t = d*L
    c = F("1.5")/(z-F(".65"))
    cost = 1/d+log_bounds(c*t)[1]-F(".5")+2*z/(3*t)+F("2.05")*c
    ap, tail = err(L,d,F("4.5")*z)
    print(260, "inf", "-", d, *(up(e) for e in (cost,ap,tail,cost+ap+tail)))
    assert cost+ap+tail < F("4.9")
    assert F(".1")*4*20000 > 6*256*4


def check_large_p3():
    """Outward bounds for large_p3.md, with L>=6000 and Z>=480."""
    L = F(6000)
    z = F(".08")*L
    # Exponential moment integral and exp(1.5), with a geometric tail.
    x = F("1.5")
    term, exp_sum, moment = F(1), F(1), F(0)
    for n in range(1, 31):
        term *= x/n
        exp_sum += term
        moment += term/n
    tail = term*x/(31-x)
    assert moment+tail < F("2.33")
    assert F("2.35")*(exp_sum+tail-1) < F("8.2")
    assert (F(".3675")*L-F("8.2"))/z > F("4.576")
    assert 1/exp_lower(F("4.576")-F("3.08")) < F(".23")
    assert F("4.576")-F("2.35")/z > F("4.57")
    loss = (1/F("4.57")+F("2.35")/z)/F(".77")/exp_lower(F("1.49"))
    assert loss < F(".066")
    m, b = F(".65"), F("1.70")
    f2 = (2*(z-m)-(z+b)/2)/(2*z+b)
    u = F(".375")*z
    f1 = (1-m/z)*(1-m/u)**2/(2*(1+b/u))
    assert f2 > F(".74") and f1 > F(".49")
    a,b,c,d,e = map(F, (".08",".17",".33",".43",".49"))
    i1 = (log_bounds(b/a)[1]-(b-a)/d)/F(".74")
    i2 = (log_bounds(c/b)[1]-(c-b)/d)/F(".49")
    i3 = F(".16")/F(".49")*(log_bounds(d/c)[1]/e +
         (1/e-1/d)*log_bounds((e-c)/(e-d))[0])
    assert i1 < F(".737") and i2 < F(".595") and i3 < F(".086")
    correction = F("2.35")*((1/a-1/d)/F(".74")+(1/b-1/d)/F(".49")+
                            (1/c-1/d)/F(".49"))/L
    assert correction < F("52.8")/L
    assert i1+i2+i3+correction < F("1.43")
    main = (4-1/d)*F(".934") - F("1.43")
    assert main > F(".133")
    # The same bounds with slack cover the progression and prime-power errors.
    assert 6*F("4.5")*z*4*L**2/exp_lower(F(".01")*L) < F(".001")
    assert 6*F("4.5")*z*L/(exp_lower(z)-1) < F(".001")
    assert F(".1")*4*20 > 6*F("4.5")*F(".08")*3
    print("Large P3: loss", up(loss), "penalty", up(i1+i2+i3+correction))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    X = 100000
    odd = primes_up_to(X)[1:]
    logs = {p: log_bounds(p) for p in odd}
    check_misc()
    check_prime_sums()
    check_table()
    check_large_p3()
    print("All rational inequalities passed.")
