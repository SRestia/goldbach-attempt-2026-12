"""有限置换网格线性规划，作探索，不是连续问题证明。"""
from math import factorial,prod
from collections import Counter
import numpy as np
from scipy.sparse import coo_matrix,hstack,vstack,eye
from scipy.optimize import linprog
from functools import lru_cache
from itertools import product
import sys,time
@lru_cache(None)
def pt(n,m):
 if not n: return [()]
 return [(i,)+p for i in range(m,n+1) for p in pt(n-i,i)]
def coefs(parts):
 return np.array([1/prod(i**j*factorial(j) for i,j in Counter(p).items()) for p in parts])
def mat(n,m):
 parts=pt(n,1)
 tags=sum([pt(i,1) for i in range(m+1)],[])
 id={p:i for i,p in enumerate(tags)}
 i=[];j=[];v=[]
 for k,p in enumerate(parts):
  def visit(prefix,s,q):
   if not q:
    i.append(id[prefix]);j.append(k);v.append(prod(1/(a**b*factorial(b)) for a,b in (Counter(p)-Counter(prefix)).items()))
    return
   a,b=q[0]
   for c in range(min(b,(m-s)//a)+1):
    visit(prefix+(a,)*c,s+a*c,q[1:])
  visit((),0,list(Counter(p).items()))
 return coo_matrix((v,(i,j))).tocsr(),tags,parts
def run(n,g=.5):
 st=time.time()
 A,t,p=mat(n,int(n*g+1e-6))
 J=np.array([len(i) for i in p])
 r=len(p)
 c=np.zeros(r+1);c[-1]=1
 d=coefs(p)*n
 print(n,A.shape,A.nnz,round(time.time()-st,2),flush=True)
 B=hstack([eye(r),-np.ones((r,1))]).tocsr()
 bds=[(-1,-1) if j==1 else (0,0) if j==2 else (-1,None) for j in J]+[(0,None)]
 out=linprog(c,A_ub=B,b_ub=np.zeros(r),A_eq=hstack([A,coo_matrix((len(t),1))]),b_eq=np.zeros(len(t)),bounds=bds)
 if not out.success:print("infeasible",flush=True)
 else:
  print("cem",out.fun,"counts",np.bincount(J,out.x[:-1]*d)[:10],"time",round(time.time()-st,2),flush=True)
  if n<=12:
   for x,y in zip(p,out.x):print(x,round(y,4))
if __name__=="__main__":
 for a in sys.argv[1:]:run(int(a),.5-1e-10)

