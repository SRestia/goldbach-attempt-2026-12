import numpy as np, itertools as it, math, collections, scipy.optimize as opt, scipy.sparse as sp
def calc(N,a,beta=.5):
 k=math.ceil(N*a-1e-8)
 def parts(size,total,lo,t=()):
  if size==1:
   if total>=lo: yield t+(total,)
   return
  for i in range(lo,total//size+1):
   yield from parts(size-1,total-i,i,t+(i,))
 arr=[];jlabel=[]; labels={};I=[];J=[];V=[]
 getid=lambda T:labels.setdefault(T,len(labels))
 for j in range(2,N//k+1):
  for pp in parts(j,N,k):
   wt=N/math.prod(pp)/math.prod(math.factorial(v) for v in collections.Counter(pp).values())
   row=len(arr);arr.append(wt);jlabel.append(pp)
   for r in range(1,min(j,int(beta*N/k))+1):
    for T in it.combinations(pp,r):
     if sum(T)<beta*N: I.append(row);J.append(getid(T));V.append(1)
 M=sp.csr_matrix((V,(I,J)),shape=(len(arr),len(labels)))
 print("dims",M.shape,M.nnz,"s",N/k,flush=True)
 cp=M.T@np.array(arr)
 res=opt.linprog(-cp,M,-np.ones(len(arr)),bounds=[(None,None)]*len(labels),method='highs',options={'time_limit':30})
 if res.status:
  print("failed",res.message);return
 sol=res.x
 print("obj",1+sum(arr)-res.fun,flush=True)
 return arr,jlabel,labels,M,res
for a in [1/6,1/6.125,1/6.25,1/6.5,1/7]:
 print('alpha',a)
 for N in [103,127,169]:
  calc(N,a)
