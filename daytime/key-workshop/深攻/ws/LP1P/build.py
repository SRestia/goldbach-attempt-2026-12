"""Numerical search only. All claims checked separately by verify.py."""
import json
from model import data,select,matrix,Counter,np
import scipy.linalg as la
def run(u=101,y=1278,low=1500000):
    E=[e for e in select(data(),u,1278,y) if e[0]>low]
    A,c,k=matrix(E)
    print(A.shape,'types',Counter(len(a) for x,a,b in E))
    I=np.array([i for i,t in enumerate(k) if t[1]>0])
    J=np.array([i for i,t in enumerate(k) if t[1]<0])
    P=A[I]
    H=(P@P.T).toarray()
    _,R,perm=la.qr(H,pivoting=True)
    r=sum(abs(R.diagonal())>1.e-8)
    b,d=perm[:r],perm[r:]
    C=la.solve_triangular(R[:r,:r],R[:r,r:])
    print('rank',r,len(I),'denominator 12 error',np.max(abs(C*12-(C*12).round())))
    K=np.r_[I[b],J]
    B=A[K]
    G=(B@B.T).toarray()
    print('ev',la.eigvalsh(G)[:6])
    G0=la.cho_factor(G)
    def proj(x):
        return x-B.T@la.cho_solve(G0,B@x)
    h=proj(c)
    x=h*0
    for j in range(301):
        x=proj(np.clip(x+(h*.03 if j<100 else 0),-1,1))
        if j in (0,19,40,100,300): print(j,c@x,np.max(abs(x)),c@x/max(abs(x)),max(abs(A@x)),flush=True)
    return E,A,k,K,I[d],C,x,c
if __name__=='__main__':
    E,A,k,K,D,C,x,c=run()
    deps=[]
    for i,row in zip(D,np.rint(12*C.T).astype(int)):
        deps.append([k[i],[[k[K[j]],int(row[j])] for j in np.flatnonzero(row)]])
    with open('certificate.json','w',encoding='ascii') as f:
        f.write('{"den":100000000000000,"relations":[')
        f.write(',\n'.join(json.dumps(z,separators=(',',':')) for z in deps))
        f.write('],\n"points":[\n')
        f.write(',\n'.join('[%d,%d]'%(m,round(t*98990000000000)) for (m,_,_),t in zip(E,x)))
        f.write(']}\n')
