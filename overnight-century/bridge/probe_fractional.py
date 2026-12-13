"""小层权优化诊断，未经区间认证，不作证明。"""
import numpy as np
from math import pi,log,exp,factorial as f,lgamma
from scipy.optimize import minimize
np.set_printoptions(precision=5,suppress=True,linewidth=150)
rng=np.random.default_rng(173905)
R=10
rr=np.arange(1,2.001,.1)
J=12
def sample(j,r0=2):
 n=8192 if j<8 else 2048
 alpha=1 if j<=4 else .65 if j<=6 else .35
 x=rng.dirichlet(np.full(j,alpha),n)
 den=np.exp(j*lgamma(alpha)-lgamma(j*alpha)-lgamma(j+1)-alpha*np.log(x).sum(1))
 s=np.arange(2**j)
 mask=np.array([(s>>i)&1 for i in range(j)],float)
 sig=(-1.)**mask.sum(0)
 A=np.empty((n,len(rr)))
 for offset in range(0,n,256):
  y=x[offset:offset+256]
  d=np.maximum(1-2*y@mask,0)
  for k,r in enumerate(rr):
   v=(d**r)@sig
   A[offset:offset+256,k]=v
 return den[:,None]*A
T=0
for j in range(3,J+1):
 a=sample(j)
 tot=np.mean(2*np.abs(a)+a,axis=0)
 print(j,tot)
 T+=tot
print(rr,T)
