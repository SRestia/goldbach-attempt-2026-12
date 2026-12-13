from search import data, N,L, M,np,Counter
from scipy.sparse import coo_matrix
def P(a):
    out=Counter()
    for mask in range(1,1<<len(a)):
        d=M.prod(t for j,t in enumerate(a) if (mask>>j)&1)
        i=((d**8).bit_length()-1)//3
        out[i]+=(-1)**mask.bit_count()
    return [(k,v) for k,v in out.items() if v]
def psi(p):
    if p>=76:return 0
    t=(.26-M.log(p)/L)/.07
    return 1/(1+M.exp(1/t-1/(1-t)))
def matrix(E):
    dic={}
    rows=[];cols=[];vs=[];c=[]
    def put(k,v):
        rows.append(dic.setdefault(k,len(dic)))
        cols.append(j);vs.append(v)
    for j,(x,a,b) in enumerate(E):
        U=M.log(b[0])
        for i,z in P(a):
            for k,y in P(b):
                put((i,k),z*y)
        for p in (1,)+a:
            if p<=3769:
                put((p,-1),U)
                put((p,-2),U*(M.log(x)-15))
        c.append(-U*sum(map(psi,a))*sum(M.log(t) for t in a if 243<=t<=1278))
    A=coo_matrix((vs,(rows,cols))).tocsr()
    return A,np.array(c),list(dic)
def select(E,U=29,V=1278,Y=3769):
    return [(x,a,b) for x,a,b in E if len(b)==2 and U<=b[0]<=V and a[0]*a[1]>3769 and all(t<=Y or t>3769 for t in a)]
def trial(E):
    A,c,k=matrix(E)
    print('shape',A.shape,A.nnz,'total',-sum(c),flush=True)
    G=(A@A.T).toarray()
    q=G.diagonal()**-.5
    g=q[:,None]*G*q
    ev,Q=np.linalg.eigh(g)
    d=sum(ev<1.e-10)
    print('null',d,'ev',ev[d],ev[-1])
    print([(k[i],round(Q[i,0],3)) for i in np.argsort(abs(Q[:,0]))[-10:]])
    B=(Q[:,d:]/ev[None,d:])@Q[:,d:].T*q[:,None]*q
    def proj(h):
        return h-A.T@(B@(A@h))
    h=proj(c)
    print('max',max(abs(h)),np.linalg.norm(h),'gain',c@h/max(abs(h)),sum(abs(h)))
    x=h*0
    for j in range(301):
        x=np.clip(x+h*.1,-1,1)
        x=proj(x)
        if j in (0,20,100,300): print(j,c@x,np.max(abs(x)),c@x/max(abs(x)),flush=True)
if __name__=='__main__':
    trial(select(data()))
