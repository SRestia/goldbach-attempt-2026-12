"""径向 L² 公式快速浮点试算。"""
from math import pi,factorial as f, exp,log,lgamma,sin,cos,gamma
from scipy.integrate import quad
def calc(r,j):
 a=2*r/j
 b=2*gamma(1-a)/a*cos(pi*a/2)*2**(-a)
 def inner(u):
  w=exp(-u)
  t=1-w
  l=(2-w)**a-w**a
  return 0 if l<=0 else exp(-u -(r+1)*log(t)+j*log(l))
 R=2*quad(inner,0,max(80,4*j),epsabs=1e-300,epsrel=1e-12)[0]
 S=exp(.5*(j*(lgamma(a)+log(b))-lgamma(2*r)+log(R))-lgamma(j+1)+r*log(2)+lgamma(r+1)-log(pi))
 def high(r,j):
  C=.478; D=.356
  v=sum(D**k / f(k) / (r+2*k)**(j-k+1) * sum(((r+2*k)*C)**l/f(l) for l in range(j-k+1)) for k in range(j+1))
  return 2**r*r/pi*((4/pi)**j*v+1/f(j)/(j-r))
 return S,high(r,j)
for r in [1,2,3,4]:
 for j in range(max(r+3,r*2+1+(1 if r%2 else 0)),26,2):
  print(r,j,*calc(r,j))

