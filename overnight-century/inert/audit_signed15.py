"""Exact-ball check by integrating the rough-weight formulas in signed 16."""
from math import factorial

from flint import acb, arb, ctx

ctx.prec = 192
gamma = arb(269)/500
ell = arb(2).log()
b = [ell**k/factorial(k) for k in range(8)]


def correction(x, analytic):
    return (2*(gamma-x)).log(analytic=analytic) + (1-gamma)/(gamma-x)


def moment(k):
    if k == 0:
        return correction(acb(0), True).real
    def integrand(x, analytic):
        val = correction(x, analytic)/(1-x)
        if k > 1:
            val *= (-(1-x).log(analytic=analytic))**(k-1)/factorial(k-1)
        return val
    res = acb.integral(integrand, 0, gamma-arb(1)/2)
    assert res.imag.contains(0)
    return res.real


def compute():
    I = [moment(k) for k in range(8)]
    u = 1+b[3]
    v = 1-b[3]-2*b[4]
    f = 2+b[2]
    j = -b[2]-2*b[3]
    F = sum((-1)**k*(b[k]+I[k]) for k in range(3))
    J = F-2*(b[3]+I[3])
    core = f*v+j*u-f*j
    box = (F-f)*(J-j)
    for label, value in zip(["u","v","f","j","F","J","core","box","sum"],[u,v,f,j,F,J,core,box,core+box]):
        print(label, value)
    assert core > arb(24889)/10000
    assert core+box > arb(11477)/10000
    return I


if __name__ == "__main__":
    compute()
