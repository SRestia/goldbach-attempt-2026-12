"""Rational bounds used for the two elementary integrals of 20C."""
from fractions import Fraction as F


def log_bounds(x):
    assert 1 <= x <= 3
    v = (x-1)/(x+1)
    lower = sum(2*v**(2*j+1)/(2*j+1) for j in range(8))
    return lower, lower+2*v**17/(17*(1-v*v))


def triple_bound(k):
    precision = 10**8
    s = 0
    for j in range(2*k):
        x = F(k+j, 6*k)
        y = x+F(1, 6*k) if j < k else x
        t = min(F(1, 2), F(5, 6)-y)/max(F(1, 6), F(1, 2)-y)
        f = log_bounds(t)[1]/(x*(1-x))
        s += (f.numerator*precision + f.denominator-1)//f.denominator
    return s, F(s, 9*k*precision)


if __name__ == "__main__":
    k = 256
    numerator, b3 = triple_bound(k)
    assert b3 < F(843, 1000)
    assert log_bounds(F(5, 3))[1] < F(511, 1000)
    assert log_bounds(F(8, 5))[0] > F(47, 100)
    bpair = F(9, 5)*F(7, 4)*(F(8, 3)*(F(3, 5)-F(47, 100))-F(3, 10))
    assert bpair == F(147, 1000)
    bonus = F(6*5**5, 120*24*6**4)
    assert bonus > F(5, 1000)
    print("Riemann upper sum scaled numerator:", numerator)
    print("2 nu3 <", b3, "< 843/1000")
    print("pair weight <", bpair)
    print("6 nu5 >=", bonus, "> 5/1000")
    print("surplus >", 1-b3-bpair+bonus, "> 15/1000")
