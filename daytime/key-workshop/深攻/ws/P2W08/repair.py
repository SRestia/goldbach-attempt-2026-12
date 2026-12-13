"""Run after scan.py with -B. LP proposes, exact integer checks decide."""
import scan
from scan import F,np,csv
from math import lcm
from scipy.optimize import linprog

def repair(H):
    m=len(H)
    vec=[(i,j) for i in range(m) for j in range(i,m) if i+j]
    A=np.array([[int(i==k)*j**a+int(j==k and i!=j)*i**a for i,j in vec] for k in range(m) for a in (0,1)])
    b=np.stack((H.sum(1),H@np.arange(m)),axis=1).ravel()
    if m==5:
        y=np.array([-4,0,4,-3,4,-2,4,1,4,4])
        assert min(y@A)>=0
        if y@b<0:return 0,int(y@b)
    # Minimal L1 distance, upper triangle.
    r=len(vec)
    eye=np.eye(r)
    t=np.array([H[i,j] for i,j in vec])
    sol=linprog(np.r_[np.zeros(r),np.ones(r)],A_eq=np.c_[A,A*0],b_eq=b,
                A_ub=np.block([[eye,-eye],[-eye,-eye]]),b_ub=np.r_[t,-t],
                options={'threads':1})
    assert sol.success
    f=[F(float(x)).limit_denominator(10**5) for x in sol.x[:r]]
    d=lcm(*(x.denominator for x in f))
    K=np.zeros_like(H)
    for (i,j),x in zip(vec,f):K[i,j]=K[j,i]=int(d*x)
    assert d<10**6 and K.min()>=0 and K[0,0]==0
    assert not ((K-d*H).sum(1)).any() and not ((K-d*H)@np.arange(m)).any()
    return d,K

with open('stats.csv') as src,open('repairs.csv','w',newline='') as dst:
    w=csv.writer(dst)
    w.writerow('n,model,den,dual,inner,ipos,c27scaled,edge,l1,integer_table'.split(','))
    for row in csv.DictReader(src):
        if not (row['model']=='reverse' or row['model']=='strong' and int(row['minentry'])<0):continue
        n=int(row['n'])
        P,models,big=scan.sample(n);H=models['true']
        label='LP'
        if row['model']=='reverse':
            label='reverse30'
            a=np.array([0,1,-1]+[0]*(len(H)-3))
            d,K=1,H+30000*np.outer(a,a)
            assert K.min()>=0 and (K[0]==H[0]).all() and ((K-H).sum(1)==0).all()
        else:d,K=repair(H)
        if d==0:
            w.writerow([n,'impossible',0,K]+['']*6)
            continue
        info=list(scan.scan(n,P,{'true':d*H,label:K},d*big))[-1][1]
        w.writerow([n,label,d,'']+[info[k] for k in ('inner','ipos','c27scaled','edge','l1')]+[K.tolist()])
        dst.flush()
