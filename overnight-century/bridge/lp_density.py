"""给定单层密度上界时的素数最大化探索 LP，不当作连续结论。"""
from lp_atoms import *
def upper(n,g=.5,h=3):
 st=time.time()
 A,t,p=mat(n,int(n*g+1e-6))
 J=np.array([len(i) for i in p]);d=coefs(p)*n
 print(n,A.shape,A.nnz,round(time.time()-st,2),flush=True)
 bds=[(-1,100) if j==1 else (-1,h) for j in J]
 out=linprog(-(J==1).astype(float),A_eq=A,b_eq=np.zeros(len(t)),bounds=bds,method="highs-ipm")
 if not out.success:print(out.message,flush=True)
 else:print("prime max",1-out.fun,"counts",np.bincount(J,(out.x+1)*d)[:10],"time",round(time.time()-st,2),flush=True)
if __name__=="__main__":
 for a in sys.argv[1:]:upper(int(a))

