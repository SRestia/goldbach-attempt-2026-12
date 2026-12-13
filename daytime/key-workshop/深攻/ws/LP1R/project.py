from search import *
from scipy import linalg
from collections import defaultdict

def choose(edges,mx=1000,side=0):
    for m,a,b in edges:
        if len(a)==2 and a[0]>75 or len(a)==3 and a[0]<=47 and a[0]*a[1]>3769:
            if len(b)>3 or any(mx<t<=3769 for t in a): continue
            if side==1 and (len(b)!=2 or b[0]>1278):continue
            if side==2 and len(b)!=2: continue
            yield m,a,b

def bins(a):
    dct=Counter()
    for d,s in divs(a):dct[((d**8).bit_length()-1)//3]+=s
    return [(j,x) for j,x in dct.items() if x and j]

def build(e):
    binsmap={a:bins(a) for m,f,g in e for a in (f,g)}
    rows=defaultdict(dict)
    procs=defaultdict(list)
    D=np.array([rhs(N-m,b) for m,a,b in e])
    lm=np.array([M.log(m) for m,a,b in e])
    target=np.array([profit(a) for m,a,b in e])*D
    for t,(m,a,b) in enumerate(e):
        for i,x in binsmap[a]:
            for j,y in binsmap[b]:rows[65*i+j][t]=x*y
        for p in (1,*a):
            if p<=3769: procs[p].append(t)
    return rows,procs,D,lm,target

def matrix(rows,procs,D,lm,keep):
    x=[];y=[];z=[];n=0
    for k in keep:
        r=rows[k]
        x.extend([n]*len(r));y.extend(r);z.extend(r.values());n+=1
    for p in sorted(procs):
        j=procs[p]
        for v in (D[j],D[j]*(lm[j]-15)):
            x.extend([n]*len(j));y.extend(j);z.extend(v);n+=1
    A=sparse.csr_matrix((z,(x,y)),(n,len(D)))
    G=(A@A.T).toarray()
    s=1/np.sqrt(G.diagonal())
    H=s[:,None]*G*s[None,:]
    return A,s,H

def generate():
    e=list(choose(sieve(),1300))
    rows,procs,D,lm,t=build(e)
    full=sorted(rows)
    # Locate and then check exact integer row identities
    B=matrix(rows,procs,D,lm,full)[0][:len(full)].astype(np.int64)
    E=(B@B.T).toarray()
    drop=[3041,841,2986,972,3961,3962]
    J=[full.index(i) for i in drop]
    K=[i for i,key in enumerate(full) if key not in drop]
    R=np.zeros((6,len(full)),dtype=np.int64)
    R[:,J]=20*np.eye(6,dtype=np.int64)
    R[:,K]=np.rint(-20*linalg.solve(E[np.ix_(K,K)],E[np.ix_(K,J)],assume_a='pos').T).astype(np.int64)
    assert not (R@B).any()
    np.savetxt('relations.csv',np.column_stack([full,R.T]),fmt='%d',delimiter=',')
    keep=[full[i] for i in K]
    A,s,H=matrix(rows,procs,D,lm,keep)
    cf=linalg.cho_factor(H)
    def proj(u):
        return u-A.T@(s*linalg.cho_solve(cf,s*(A@u)))
    u=t*.05
    for i in range(110):
        v=proj(u)
        u=np.clip(v+(t*.01 if i<50 else 0),-1,1)
    v=proj(.95*v)
    z=np.rint(v*2**48).astype(np.int64)
    np.savetxt('solution.csv',np.column_stack([[m for m,a,b in e],z]),fmt='%d',delimiter=',')
    print('A',A.shape,'seed',max(abs(v)),t@v,'numerical residual',max(abs(A@v)))
if __name__=='__main__':
    generate()
