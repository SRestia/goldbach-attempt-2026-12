"""小层权优化诊断，未经区间认证，不作证明。"""
import numpy as np
from math import pi,log,exp,factorial as f,lgamma
from scipy.optimize import minimize
np.set_printoptions(precision=5,suppress=True,linewidth=150)
rng=np.random.default_rng(173905)
R=10
J=10
def sample(j,r0=2):
 n=8192 if j<8 else 4096
 alpha=1 if j<=4 else .8 if j<=6 else .55
 x=rng.dirichlet(np.full(j,alpha),n)
 den=np.exp(j*lgamma(alpha)-lgamma(j*alpha)-lgamma(j+1)-alpha*np.log(x).sum(1))
 s=np.arange(2**j)
 mask=np.array([(s>>i)&1 for i in range(j)],float)
 sig=(-1.)**mask.sum(0)
 A=np.empty((n,R+1-r0))
 for offset in range(0,n,256):
  y=x[offset:offset+256]
  d=np.maximum(1-2*y@mask,0)
  c=d**(r0-1)
  for r in range(r0,R+1):
   c*=d
   v=c@sig
   if j>r and (j-r)%2==0:v[:]=0
   if r>=j-1: v=np.maximum(v,0)
   if r==j-3:v=np.minimum(v,0)
   A[offset:offset+256,r-r0]=v
 return den[:,None]*A
AA=[sample(j) for j in range(3,J+1)]
for j,a in enumerate(AA,3):
 print(j,a.mean(0), "  abs ",np.abs(a).mean(0)[:4])
def high(r,j):
 if (r-j)%2==0:return 0
 C=.478; D=.356
 v=sum(D**k / f(k) / (r+2*k)**(j-k+1) * sum(((r+2*k)*C)**l/f(l) for l in range(j-k+1)) for k in range(j+1))
 return 2**r*r/pi*((4/pi)**j*v+1/f(j)/(j-r))
tails=np.array([sum(high(r,j) for j in range(J+1,60)) for r in range(2,R+1)])
print("fourier tails",tails)

A=np.concatenate([a/len(a) for a in AA[1:]])
J3=AA[0]/len(AA[0])
x=np.linspace(.00005,.49995,5000)
J2=(1-(1-2*x[:,None])**np.arange(2,R+1)[None,:])/x[:,None]/(1-x[:,None])/10000
def prep(z):return np.r_[1-z.sum(),z]
def obj(z,sigma=.2,tailpen=3):
 v=prep(z)
 y=A@v
 grad=A.T@np.where(y>0,3,-1)+tailpen*tails*np.sign(v)
 for J in [J2,J3]:
  grad+=J.T@np.where(J@v>0,sigma,-1)
 return grad@v,grad[1:]-grad[0]
for sigma in [.16,.21,.26,.3]:
 for pen in [0,3]:
  out=minimize(obj,np.zeros(R-2),args=(sigma,pen),jac=True,method='BFGS',options={'maxiter':2000})
  v=prep(out.x)
  print("cost",sigma,pen,out.fun,"profile",v,"residual tail",tails@np.abs(v),"c",2*np.arange(2,R+1)@v)
  print("j2",sum(J2@v),sum(abs(J2@v)))
  for j,a in enumerate(AA,3):
   y=a@v
   print(j,round(y.mean(),6),round(np.abs(y).mean(),6),end="; ")
  print()
