import numpy as np
from scipy.optimize import linprog
from math import *
du=1e-4
t=np.arange(0,31+du,du)
F=t*0+1;f=t*0
for i in range(20001,len(t)):
 f[i]=f[i-1]+du*.5*(F[i-10000]/t[i-10000]+F[i-10001]/t[i-10001])
 if i>30000:F[i]=F[i-1]+du*.5*(f[i-10000]/t[i-10000]+f[i-10001]/t[i-10001])
def evalF(s):return np.interp(s,t,F)/s
def evalf(s):return np.interp(s,t,f)/s
def run():
 for n in [120]:
  for m in list(range(5,30)):
   C=[]
   for i in range(m,n//3+1):
    for j in range(i,(n-i)//2+1):
     c=np.zeros(n//2-m)
     for u in [i,j,n-i-j]:
      if u<n//2:c[u-m]-=1
     C.append(c)
   x=np.arange(m,n//2)
   cost=evalF((n/2-x-.5)/m)/(x+.5)
   r=linprog(cost,A_ub=np.array(C),b_ub=-np.ones(len(C)),bounds=(0,1),method='highs')
   if r.success: print(n,m,round(m/n,4),round((evalf(.5*n/m)-r.fun)*n/m,6),np.round(r.x[::5],2))
if __name__=='__main__':run()
