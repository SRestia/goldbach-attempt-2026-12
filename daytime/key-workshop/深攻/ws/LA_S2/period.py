"""Finite certificate for the stronger cap A_d<=L. Python -B period.py."""
from mpmath import iv as v
v.dps=30
pi=v.pi
h=v.mpf(1)/4
d=v.mpf(79)/100
def gamma_stirling(z):
    # Binet integral remainder in log Gamma: |R| <= 1/(12 Re(z+64)).
    u=z+64
    val=(u-v.mpf(1)/2)*v.log(u)-u+v.log(2*pi)/2+1/(12*u)
    # Euler-Maclaurin following 1/(12u): error <= 1/(180 Re(u)^3).
    err=v.mpf([-1,1])/(180*64**3)
    num=v.exp(val+v.mpc(err,err))
    for i in range(64):num/=z+i
    return num
def parts(j):
    s=v.mpc(v.mpf(1)/2,j*h)
    g=gamma_stirling(s)
    fac=2
    for k in range(3,9):
        fac*=k
        yield v.exp(s*((k-1)*v.log(d)-d/2))*g**k/(fac*gamma_stirling(s*k))
omitted=v.mpf(1)/5000
def energy():
    S=v.mpf(0)
    for j in range(9):
        zz=list(parts(j))
        mass=abs(sum(zz))
        print(j,mass)
        S+=(1 if j==0 else 2)*(mass+omitted)**2/(v.mpf(1)/4+(h*j)**2)
    S*=h/(2*pi)
    tail=(sum(abs(t) for t in zz)+omitted)**2/(8*pi*h)
    upper=(S+tail)*v.exp(d*d/24)*v.mpf(524389)/10**6
    print('grid',S,'tail',tail,'loss upper',upper)
    assert upper < v.mpf(169)/1000
if __name__=='__main__':energy()
