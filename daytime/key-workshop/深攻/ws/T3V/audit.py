"""Local arithmetic checks. Run D:/anaconda/python.exe -I -B audit.py."""
import os
for name in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
import math as m
import csv
import numpy as np
NMAX=5_000_000
i=np.arange(NMAX+1,dtype=np.int32)
spf=i.copy()
for p in range(2,m.isqrt(NMAX)+1):
    if spf[p]==p:
        np.minimum(spf[p*p::p],p,out=spf[p*p::p])
pr=(i>1)&(i==spf)
mu=np.zeros(NMAX+1,dtype=np.int8)
mu[1]=1
for j in range(1,NMAX.bit_length()):
    x=i[2**j:2**(j+1)]
    y=x//spf[x]
    mu[x]=-mu[y]*(spf[x]!=spf[y])
def fac(n):
    while n>1:
        p=int(spf[n])
        yield p
        n//=p
def divs(ps):
    ds=[1]
    for p in ps:
        ds+= [p*d for d in ds]
    return ds
def rho(t):
    if t<=.001: return 0.
    if t>=.999: return 1.
    return 1/(1+m.exp(max(-700,min(700,1/t-1/(1-t)))))
def run(n,h,eta,stress=False,smooth=False,ha=False):
    L=m.log(n)
    z=2 if stress else int(m.exp(.35*L**.8))
    Y=n**eta
    K=n**(.5-h/2)
    M=.6601618158468696*n/L*m.prod((p-1)/(p-2) for p in set(fac(n)) if p>2)
    rng=np.random.default_rng(71031+n)
    # On a pair pick just one endpoint for U. On other primes use a fair bit.
    u=rng.integers(2,size=n+1,dtype=np.int8)
    lo=i[1:n//2]
    paired=lo[pr[lo]&pr[n-lo]]
    u[n-paired]=1-u[paired]
    if pr[n//2]: u[n//2]=0
    assert not np.any(u[paired]*u[n-paired])
    rand=rng.integers(2,size=n+1,dtype=np.int8)
    eps=rng.choice([-1,1],size=n+1).astype(np.int8)
    delta=rng.choice([-1,1],size=n+1).astype(np.int8)
    labels=['true','V','half','Uleft','lock','reflect']
    if ha:
        labels=['Cy','HA2']
        y=int(m.exp(m.sqrt(L)))
        Vy=m.prod(1-1/p for p in range(2,y+1) if pr[p])
    keys='P O C B I II removed tail cell_abs atom_abs semis U_P_both'.split()
    totals=np.zeros((len(labels),len(keys)))
    err=0.
    counts=[0,0,0]
    def W(a):
        if a>Y: return 0.
        return rho(2-2*m.log(a)/m.log(Y)) if smooth else 1.
    rs=i[n//2+1:n]
    support=pr[n-rs] if not ha else ((n-rs==1)|(spf[n-rs]>y))
    rs=rs[(spf[rs]>z)&(mu[rs]!=0)&support]
    for r0 in rs:
        r=int(r0)
        b=n-r
        ps=list(fac(r))
        ds=divs(ps)
        mr=int(mu[r])
        lr=m.log(r)
        def f(t): return t*rho(t/h-1)
        fs={}
        G=0.
        for d in ds:
            t=.5-m.log(d)/lr
            fd=f(t)
            if fd: fs[d]=fd
            G+=int(mu[d])*(t-fd+f(-t))
        H=sum(int(mu[d])*v for d,v in fs.items())
        B=mr*H
        # Direct I and uncombined II from the four factors d,a,v,t.
        short={a:int(mu[a])*W(a) for a in ds if a<=Y}
        long={a:int(mu[a])*(1-W(a)) for a in ds if W(a)<1}
        I=T=atom=0.
        for d,fd in fs.items():
            rem=r//d
            for a,ma in short.items():
                if rem%a==0:
                    I-=fd*ma*sum(mv for v,mv in short.items() if (rem//a)%v==0)
            for a,ma in long.items():
                if rem%a==0:
                    for v,mv in long.items():
                        if (rem//a)%v==0:
                            val=fd*ma*mv
                            T+=val
                            atom+=abs(val)
        # Independent grouped formula. On k>K all short a have disappeared.
        small=tail=cell=0.
        for k in ds:
            c=r//k
            if c==1: continue
            beta=-sum(mv for v,mv in short.items() if c%v==0)
            if not beta: continue
            alpha=sum(fd*int(mu[k//d])*(1-W(k//d)) for d,fd in fs.items() if k%d==0)
            if k<=K:
                small+=alpha*beta
            else:
                pure=int(mu[k])*sum(int(mu[d])*fd for d,fd in fs.items() if k%d==0)
                assert abs(pure-alpha)<1e-11
                tail+=pure*beta
                cell+=abs(pure*beta)
        prime=int(pr[r])
        err=max(err,abs(prime-H-G+B),abs(B-I-T),abs(T-small-tail))
        counts[0]+=prime
        counts[1]+=int(any(d>1 for d in short))
        semi=0.
        locked=1
        if len(ps)==2 and n**.10<ps[0]<=n**.40 and ps[0]>Y and ps[0]<=K<ps[1]:
            semi=.5
            assert abs(tail-.5)<1e-11
            locked+=int(eps[ps[1]])*int(delta[ps[0]])
            counts[2]+=1
        if ha:
            wt=np.array([1,1+mr*int(ps[0]>y)])/Vy
        else:
            wt=np.array([1,1-prime,2*int(rand[b]),2*int(u[b]),locked,1+mr])*m.log(b)
        totals+=wt[:,None]*np.array([prime,H,G,B,I,T,small,tail,cell,atom,semi,0])
    assert err<1e-10
    if not ha:
        totals[3,-1]=np.sum(4*u[paired]*u[n-paired]*np.log(paired))
        assert totals[3,-1]==0
        assert totals[1,0]==totals[-1,0]==0
        assert np.array_equal(totals[0,5:11],totals[1,5:11])
        assert abs(totals[1,4]-totals[0,4]-totals[0,0]/2)<1e-7
    else:
        assert totals[1,0]==0
    print(n,z,round(Y,3),round(K,3),smooth,'counts',counts,'maxerr',err)
    print('model',' '.join(keys))
    for label,vals in zip(labels,totals/M):
        print(label,*['%.6f'%a for a in vals])
        row=dict(N=n,h=h,eta=eta,z=z,Y=Y,K=K,smooth=smooth,model=label,M=M,
                 pairs=counts[0],nontrivial=counts[1],selected=counts[2],maxerr=err)
        row.update(zip(keys,vals))
        # This column only has a double-end interpretation for Uleft.
        if label!='Uleft': row['U_P_both']=''
        yield row
rows=[]
for n in (1_000_000,2_000_000,5_000_000):
    rows.extend(run(n,.05,.02))
for smooth in (False,True):
    rows.extend(run(5_000_000,.22,.108,True,smooth))
rows.extend(run(5_000_000,.05,.02,ha=True))
with open('audit.csv','w',newline='',encoding='utf-8') as out:
    writer=csv.DictWriter(out,fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
