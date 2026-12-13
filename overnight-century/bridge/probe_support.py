"""D2 的支撑与 Dirichlet Cauchy 权试算。不作证明。"""
from math import pi,factorial as f, exp,log,lgamma,sin,cos,gamma
import numpy as np
rng=np.random.default_rng(2653)
def sample(j,g,n):
 x=np.sort(rng.dirichlet(np.full(j,g),n),axis=1)
 den=np.exp(j*lgamma(g)-lgamma(j*g)-lgamma(j+1)-g*np.log(x).sum(1))
 mask=np.array([(np.arange(2**j)>>i)&1 for i in range(j)],float)
 sig=(-1.)**mask.sum(0)
 a=np.zeros(n); bounded=x[:,-1]<.5
 valid=bounded.copy()
 for off in range(0,n,256):
  y=x[off:off+256]
  z=1-2*y@mask
  v=(np.maximum(z,0)**2)@sig
  s=y[:,:3].sum(1)[:,None]
  ok=((z[:,::8]>0)&(z[:,::8]<2*s)).any(1)
  valid[off:off+256]&=ok
  v[~ok]=0
  a[off:off+256]=v
 a[~valid]=0
 aa=np.abs(a)*den
 return x,aa,valid
for j in [7,9,11]:
 x,y,v=sample(j,4/j,80000)
 print(j,"support",v.mean(),"actual",(y>1e-12).mean(),"mean",y.mean(),"std",y.std(),"weighted dirichlet scale",np.average(np.log(x),axis=0,weights=y).mean())
 print("support Cauchy",np.sqrt(v.mean()*np.mean(y*y)))
 for m in [2,2.5,3,3.5,4,4.5,5,5.5,6]:
  b=m/j;g=4/j
  w=np.exp((b-g)*np.log(x).sum(1))
  print(m,np.sqrt((v*w).mean()*(y*y/w).mean()),np.sqrt((w*(x[:,-1]<.5)).mean()*(y*y/w).mean()))

