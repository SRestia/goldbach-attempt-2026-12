"""以一个小因子标签强制 Selberg 平方的正余量，浮点预估。"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from math import log
b=.25
def larg(u):
 return (1+max(0,log((u-b)/b)))/u if u>b else (4 if u==b else 0)
def penalty(t,z,h=4,b=.25,w=0):
 w=max(w,b-t,t)
 B=b-w
 l=2/(2*b-t)*log((2*b-t)/w-1)
 def f(s):
  d=t+s
  u=1-t-b+d
  v=1-t-2*b+d
  r=1-t-3*b+d
  p1=larg(u)/(b-d) if d<B else 0
  p2=larg(v)*log((b-max(0,d-B))/(b-min(B,d)))/(2*b-d) if d<2*B else 0
  p3=larg(r)*(d*d-3*max(0,d-B)**2+3*max(0,d-2*B)**2)/12/w**3 if d<3*B else 0
  return (z*z-s*s)/b**2*(p1+p2+p3)
 p=quad(f,-z,z,points=[0,B-t,2*B-t],epsabs=1e-8)[0]
 p+=z*z/b**2*max(0,t**3-4*max(0,t-B)**3)/(144*w**4)
 return (l*z*z/b**2-h*p)/t
def best(t,h=4):
 opt=minimize_scalar(lambda z:-penalty(t,z,h),bounds=(.000001,t),method='bounded')
 return -opt.fun,opt.x/t
for h in [4,5,6,8,12,20,40]:
 t=np.linspace(.0001,.1666,100)
 a=np.array([best(x,h) for x in t])
 print(h,np.trapz(a[:,0],t),np.c_[t,a][::10].round(5))

