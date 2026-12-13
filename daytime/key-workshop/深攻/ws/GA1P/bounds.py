"""Integer enclosures for the sieve delay equations. No floating-point input."""

from fractions import Fraction as Q
from array import array
D=10**13
n=200000
def ceildiv(a,b): return (a+b-1)//b
def show(a,b): return (a.numerator*10**9//a.denominator/10**9,ceildiv(b.numerator*10**9,b.denominator)/10**9)
# A=sF/(2 exp(gamma)), C=sf/(2 exp(gamma)), constant from 1 to 2.
a=array("q",[D])*(n+1)
b=array("q",[D])*(n+1)
c=array("q",[0])*(n+1)
d=array("q",[0])*(n+1)
for j in range(n,9*n):
    i=j-n
    a.append(a[-1]+c[i]//(j+1))
    b.append(b[-1]+ceildiv(d[i+1],j))
    c.append(c[-1]+a[i]//(j+1))
    d.append(d[-1]+ceildiv(b[i+1],j))
    if j+1==399*n//100:
        print('upper',show(Q(2000*a[-1],499*D),Q(2000*b[-1],499*D)))
        print('lower',show(Q(2000*c[-1],499*D),Q(2000*d[-1],499*D)))
A,B,C,E=a[-1],b[-1],c[-1],d[-1]
w0,w1=Q(A+C,D),Q(B+E,D)
print('w',show(w0,w1))
x=Q(7,25)
h0=sum(2*x**j/j for j in range(1,42,2))
h1=h0+2*x**43/(43*(1-x*x))
print('h',show(h0,h1))
print('K',show((w0-1)**2-h1**2,(w1-1)**2-h0**2))

