"""标记后的筛上界线性组合试算，非证明。"""
import numpy as np
from math import pi,log,exp,factorial as f,lgamma
from scipy.optimize import minimize
rng=np.random.default_rng(514003)
np.set_printoptions(precision=6,suppress=True,linewidth=180)
R=8; J=10
G=[.25,.22,.18,.12,.08]
F=[.25,.15,.07]
def sample(j,g=.5):
 n=32768 if j<8 else 8192
 a=1 if j<5 else .75 if j<9 else .55
 x=rng.dirichlet(np.full(j,a),n)
 den=np.exp(j*lgamma(a)-lgamma(j*a)-lgamma(j+1)-a*np.log(x).sum(1))
 mask=np.array([(np.arange(2**j)>>i)&1 for i in range(j)],float)
 sig=(-1.)**mask.sum(0)
 A=[]; y0=[]
 for offset in range(0,n,128):
  y=x[offset:offset+128]
  s=y@mask/g
  d=np.maximum(1-s,0)
  ar=[];cost=[]
  for r in range(2,R+1):
   v=(d**r)@sig
   if j>r and (j-r)%2==0 and g==.5:v[:]=0
   if r>=j-1:v=np.maximum(v,0)
   if j==r+3 and g==.5:v=np.minimum(v,0)
   ar.append(v);cost.append(r/g)
  for g1 in G:
   v=np.maximum(1-s*.5/g1,0)@sig
   ar.append(v**2);cost.append(.5/g1/g)
  for g1 in F:
   v=np.maximum(1-s*.5/g1,0)@sig
   v2=np.maximum(1-s*.5/(.5-g1),0)@sig
   ar.append(v*v2);cost.append(.5/(.5-g1)/g)
  A.append(np.stack(ar,axis=1))
 A=np.concatenate(A)
 A[np.abs(A)<1e-12]=0
 return A,den/n,np.min(x,axis=1)
def main(g,mode):
 S=[sample(j,g) for j in range(2,J+1)]
 A=np.concatenate([a for a,d,x in S])
 den=np.concatenate([d for a,d,x in S])
 T=np.zeros(len(A)); T[:len(S[0][0])]=2*S[0][2]*mode
 cost=np.r_[np.arange(2,R+1)/g,.5/np.array(G)/g,.5/(.5-np.array(F))/g]
 def obj(z,mix):
  v=np.r_[1-z.sum(),z]
  h=T-A@v
  if mix:
   q=np.sqrt(h*h+mix**2)
   pen=2*(h+q)
   dY=2*den*(1+h/q)
  else:
   pen=4*np.maximum(h,0)
   dY=4*den*(h>0)
  grad=cost-A.T@dY
  return cost@v+den@pen,grad[1:]-grad[0]
 z=np.zeros(A.shape[1]-1);z[R-2]=1
 for mix in [1e-7,1e-11,0]:
  res=minimize(obj,z,args=(mix,),jac=True,method='BFGS',options={'maxiter':500})
  z=res.x
 v=np.r_[1-z.sum(),z]
 print("g",g,"mode",mode,res.fun,cost@v,v)
 for j,(a,d,x) in enumerate(S,2):
  h=a@v; t=2*x*mode if j==2 else 0
  print(j,round(d@np.maximum(t-h,0),6),round(d@h,6),end="; ")
 print()
for g in [.5,.46]:
 for m in [0,1]:main(g,m)

