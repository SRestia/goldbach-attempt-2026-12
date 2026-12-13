"""signed 15。全部误差按有理上下界。"""
from fractions import Fraction as F
from math import factorial

def logs(x,k=12):
    z=(x-1)/(x+1)
    assert 0<=z<=F(1,3)
    l=2*sum(z**(2*i+1)/(2*i+1) for i in range(k))
    return l,l+2*z**(2*k+1)/((2*k+1)*(1-z*z))

def w(s):
    a,b=logs(2*s*(F(3,2)-s),4)
    return 1/s-b/(1-s),1/s-a/(1-s)

def integrals(gamma):
    n=2048
    h=(gamma-F(1,2))/n
    assert F(1,2)<gamma<F(7,13)
    a=[0,0,0]; b=[0,0,0]
    sc=10**12
    for i in range(n):
        x=h*i; y=x+h
        a[0]+=(w(F(1,2)+y)[0]*sc).__floor__()
        b[0]+=(w(F(1,2)+x)[1]*sc).__ceil__()
        # J_2,J_3 increase, the factor in parentheses in (15.5) decreases.
        l=logs(1/(1-x),4)[0]
        u=logs(1/(1-y),4)[1]
        L=logs(2*(gamma-y),4)[0]+(1-gamma)/(gamma-y)
        U=logs(2*(gamma-x),4)[1]+(1-gamma)/(gamma-x)
        for j in (1,2):
            a[j]+=(sc*L*l**j/factorial(j)/(1-x)).__floor__()
            b[j]+=(sc*U*u**j/factorial(j)/(1-y)).__ceil__()
    return [v*h/sc for v in a],[v*h/sc for v in b]

def verify(gamma):
    a,b=integrals(gamma)
    l,r=logs(F(2))
    lb=[l**j/factorial(j) for j in range(5)]
    ub=[r**j/factorial(j) for j in range(5)]
    # j0 = -j is positive. core = f*v + j0*(f-u).
    fl=2+lb[2]; fu=2+ub[2]
    jl=lb[2]+2*lb[3]; ju=ub[2]+2*ub[3]
    ul=1+lb[3]; uu=1+ub[3]
    vl=1-ub[3]-2*ub[4]
    core=fl*vl+jl*(fl-uu)
    cl=1-r+a[0]+(1-gamma)*w(gamma)[0]
    cu=1-l+b[0]+(1-gamma)*w(gamma)[1]
    Fl=cl+lb[2]+a[1]; Fu=cu+ub[2]+b[1]
    Jl=Fl-2*(ub[3]+b[2]); Ju=Fu-2*(lb[3]+a[2])
    assert 0<Jl<Ju and 0<Fl<Fu<fl and fl>uu and vl>0
    box=(Fl-fu)*(Ju+ju)
    print("gamma",gamma,"all lower bounds scaled by 10^9")
    for label,value in (("core",core),("box",box),("margin",core+box)):
        print(label,(value*10**9).__floor__())
    assert core>F("2.4889")
    assert core+box>F("1.1477")
verify(F(".538"))

