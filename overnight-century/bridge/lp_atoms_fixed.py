"""固定上下界方式扫描半素数指标 LP。只供寻路。"""
from lp_atoms import *
def runfixed(n,g=.5,h=3):
 st=time.time()
 A,t,p=mat(n,int(n*g+1e-6))
 J=np.array([len(i) for i in p])
 d=coefs(p)*n
 print(n,A.shape,A.nnz,round(time.time()-st,2),flush=True)
 bds=[(-100,h) if j==1 else (0,0) if j==2 else (-1,h) for j in J]
 out=linprog((J==1).astype(float),A_eq=A,b_eq=np.zeros(len(t)),bounds=bds,method="highs-ipm")
 if not out.success: print(out.message, flush=True)
 else:
  print("h1",out.fun,"counts",np.bincount(J,out.x*d)[:10],"time",round(time.time()-st,2),flush=True)
if __name__=="__main__":
 for a in sys.argv[1:]:runfixed(int(a),.5-1e-10)

