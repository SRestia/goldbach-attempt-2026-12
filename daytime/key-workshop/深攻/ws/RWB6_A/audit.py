"""Run python -B audit.py. Extra fixed-centre controls; no network or external files."""
import os
for var in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:os.environ[var]='1'
import numpy as np, math, csv
import probe,check
from math import log,ceil,gcd,isqrt
t=check.t
def get(n):
    mu,p,la=probe.arithmetic(n)
    sp=np.arange(n+1)
    for k in np.flatnonzero(p)[::-1]:sp[k::k]=k
    a=np.arange(n+1); q=a//np.maximum(sp,1)
    semi=(sp<q)&p[q]
    return mu,p,la,sp,semi
def triangles(x,y,L,J):
    # all 01 bands by truncated powers (low and high start on opposite sides)
    z=x+y; w=L/J
    def area(h,up):
        u=(np.maximum if up else np.minimum)(z-h,0)
        return u*u*((L*z-2*x*y)-(2/3)*(L-z)*u-u*u/6)
    for i in range(2*J):
        yield (area(w*i,True)-area(w*(i+1),True) if i>=J else
               area(w*(i+1),False)-area(w*i,False))
def rows(n,mode):
    L=log(n); J=ceil(L); w=L/J
    mu,p,la,sp,semi=get(n)
    m=np.arange(2,n-1)
    if mode==1:m=m[(m*4>=n)&(m*4<=3*n)&(np.gcd(m,30)==1)&(np.gcd(n-m,30)==1)]
    r=n-m; assert np.array_equal(m[::-1],r)
    M=n/2 if mode==1 else n-3
    B=2*J if mode==1 else 3
    d=np.flatnonzero(mu[1:n-1])+1
    cnt=(n-2)//d-(d==1)
    ds=np.repeat(d,cnt)
    hosts=(np.arange(len(ds))-np.repeat(cnt.cumsum()-cnt,cnt)+1+(ds==1))*ds
    start=np.r_[0,np.bincount(hosts,minlength=n+1).cumsum()]
    ds=ds[np.argsort(hosts,kind='stable')]; hosts.sort()
    lg=np.log(np.maximum(np.arange(n+1),1))
    def joint(a,b,kind='real'):
        # D5 changes the right terminal jump and compensates at 1.
        out=np.empty((len(a),B))
        for i in range(0,len(a),4500):
            aa=a[i:i+4500]; bb=b[i:i+4500]
            u=start[aa+1]-start[aa]; v=(start[bb+1]-start[bb] if kind=='real' else np.full(len(bb),2))
            counts=u*v
            row=np.repeat(np.arange(len(aa)),counts)
            j=np.arange(len(row))-np.repeat(counts.cumsum()-counts,counts)
            dx=ds[start[aa[row]]+j//v[row]]
            if kind=='real':
                dy=ds[start[bb[row]]+j%v[row]]
                sign=mu[dx]*mu[dy]
            else:
                dy=np.where(j%2,bb[row],1); sign=mu[dx]*np.where(j%2,-1,1)
            x=lg[dx]; y=lg[dy]
            if mode==1:vals=triangles(x,y,L,J)
            else:
                z=(x+y)/L
                vals=[L*L*check.primitive(z,h)*f for h,f in [(1,z<1),(1.5,z>1.5),(0,True)]]
            for k,value in enumerate(vals):
                out[i:i+len(aa),k]=np.bincount(row,sign*value,minlength=len(aa))
        return out
    orig=joint(m,r)
    if mode==1:
        rho=sum(gcd(a*(n-a),30)==1 for a in range(30))/30
        pool=d[np.gcd(d,30)==1]
        mod=np.zeros(B)
        for a in pool[pool<=isqrt(n)]:
            b=pool[(pool>=a)&(pool<=n//a)]
            g=np.gcd(a,b)
            wt=M*rho*float(mu[a])*mu[b]*(1+(b>a).astype(int))*g*(n%g==0)/(a*b)
            for j,val in enumerate(triangles(lg[a],lg[b],L,J)):
                if j<J:mod[j]+=wt@val
    else:
        # quadratic marginal via polarization, include zero mu if D5 changes terminal
        x=lg[1:n-1]/L
        def marginal(vec):
            a=vec[1:n-1]/M
            return np.array([L*L*check.margin(x,a,h,u) for h,u in [(1,False),(1.5,True),(0,True)]])
        def col(w):
            return mu*np.bincount(ds,weights=w[hosts-2],minlength=n+1)
    pp=p[m]&p[r]; one=np.ones(len(m))
    def record(name,u=one,v=None,other=None,dc=None,count=0):
        if v is None:v=u
        assert name in ['U0','indep','lambda','MCfull','V0','reflect'] or np.all((u*v[::-1])[pp]==1)
        a=(u*v[::-1])@orig if other is None else other
        if mode==1:
            z=(a-mod)/(M*w); base=mod.sum()/(M*L); score=a.sum()/(M*L)
            ret=[z.min(),z.argmin(),z[J:].min(),z.min()>=-2 and base>=5]
        else:
            c=col(u); e=col(v)
            if dc is not None:e=e+dc
            marg=marginal(c) if np.array_equal(c,e) else (marginal(c+e)-marginal(c-e))/4
            lo,hi,allz=a/M-marg
            z=np.array([lo,allz-lo-hi,hi])
            base=marg[2]; score=a[2]/M
            ret=[*z,np.all(z>=[-.10,-.32,-.20])]
        return [n,mode,name,int(count),pp.sum(),base,score,*ret]
    yield record('true')
    rng=np.random.default_rng(61002+n)
    chi=np.ones(n+1,dtype=int); chi[p]=rng.choice([-1,1],p.sum())
    a=np.arange(2,n-1); a=a[p[a]&p[n-a]&(2*a<n)]
    chi[n-a]=-chi[a]
    if p[n//2]:chi[n//2]=-1
    for a in range(2,n):
        if not p[a]:chi[a]=chi[sp[a]]*chi[a//sp[a]]
    assert np.all((1+chi[m[pp]])*(1+chi[r[pp]])==0)
    yield record('U0',np.where(p[m],1.+chi[m],1))
    yield record('MCfull',1.+chi[m])
    yield record('V0',1.-pp)
    yield record('indep',np.where(p[m],rng.choice([0.,2.],len(m)),1))
    lam=np.ones(n+1,dtype=int)
    for a in range(2,n):lam[a]=-lam[a//sp[a]]
    yield record('lambda',1.+lam[m])
    yield record('reflect',1.-lam[m]*lam[r],one)
    yield record('Ufix',np.where(p[m]&~pp,1.+chi[m],1))
    yield record('MCfix',np.where(pp,1.,1.+chi[m]))
    # exact balanced signs within 30-AP short blocks, target weakest true high band (01) or middle joint (02)
    if mode==1:
        j=J+np.argmin(orig.sum(axis=0)[J:]); cost=orig[:,j]
    else:cost=orig[:,2]-orig[:,0]-orig[:,1]
    ids=np.flatnonzero(p[m]&~pp)
    keys=(m[ids]//4096)*30+m[ids]%30
    u=one.copy()
    for key in np.unique(keys):
        ii=ids[keys==key]; ii=ii[np.argsort(cost[ii],kind='stable')]; h=len(ii)//2
        u[ii[:h]]=2; u[ii[len(ii)-h:]]=0
    yield record('APsort',u,count=np.sum(u!=1))
    # p+kq star: frozen all N-pair primes. k = 7*ell (01) or 3*ell (02).
    c=7 if mode==1 else 3
    vals=np.flatnonzero(p); ks=c*vals[(vals>c)&(vals<16)]
    u=one.copy(); v=one.copy(); hit=np.zeros(n+1,bool); nf=0
    for k in ks:
        ix=ids[(r[ids]%k==0)&(m[ids]>n*.32)&(m[ids]<n*.46)]
        q=r[ix]//k
        ok=p[q]&~p[n-q]&(q>max(ks))&~hit[m[ix]]
        ix=ix[ok]; q=q[ok];hit[m[ix]]=True
        u[ix]=1.+chi[q]; v[ix]=1.-chi[q]
        nf+=len(ix)
        for a in q:
            if a>=m[0] and a<=m[-1] and m[np.searchsorted(m,a)]==a:
                u[np.searchsorted(m,a)]=v[np.searchsorted(m,a)]=1.+chi[a]
    yield record('starP',u,count=nf)
    yield record('starSync',u+np.where(hit[r],u[::-1]-1,0),count=nf)
    yield record('starCut',v+np.where(hit[r],u[::-1]-1,0),count=nf)
    for tag,choose in [('G8', (la[m]==0)&(la[r]==0)),
                       ('S4b',semi[m]&semi[r]&(sp[m]**1.>=n**.40)&(sp[m]<=n**.44)&
                        (sp[r]>=n**.40)&(sp[r]<=n**.44)&(np.gcd(m,r)==1))]:
        ii=np.flatnonzero(choose&(m<r))
        for k in (4,16,64):
            u=one.copy();u[ii]=k*(rng.random(len(ii))<1/k);u[-1-ii]=u[ii]
            yield record(tag+str(k),u,count=len(ii))
    # D5_1 tail perturbation; right column vector is in host order, reverse before using on edges.
    extra=joint(m,r,'pole')
    for tag,sel in [('D5',one),('D5comp',(~p[m]).astype(float))]:
        delta=.5*(mu[m]-mu[r])*sel
        dc=np.zeros(n+1); dc[m]=delta; dc[1]=-sum(delta)
        yield record(tag,other=orig.sum(axis=0)-delta[::-1]@extra,dc=dc,count=np.count_nonzero(delta))
    for power in (.30,.375):
        ids=np.flatnonzero(semi[m]&semi[r]&(sp[m]>n**power)&(sp[r]>n**power)&(np.gcd(m,r)==1)&(sp[m]<sp[r]))
        ids=ids[np.argsort(np.log(sp[r[ids]]/sp[m[ids]]),kind='stable')]
        changed=[]; ends=[]
        while len(ids)>1:
            i=ids[-1];ids=ids[:-1]
            jj=np.flatnonzero((np.gcd(m[ids],m[i])==1)&(np.gcd(r[ids],r[i])==1))
            if not len(jj):continue
            j=ids[jj[-1]];ids=np.delete(ids,jj[-1]);changed.extend([i,j]);ends.extend([j,i])
        ii=np.array(changed,dtype=int); jj=np.array(ends,dtype=int)
        dif=(joint(m[ii],m[jj])+joint(r[ii],r[jj])-2*orig[ii]).sum(axis=0)
        yield record('RWB'+str(power),other=orig.sum(axis=0)+dif,count=len(ii)//2)
if __name__=='__main__':
    with open('shadows.csv','w',newline='') as file:
        writer=csv.writer(file);writer.writerow(['N','mode','name','selected','pp','base','score','min_or_Z0','j_or_Z1','highmin_or_Z2','pass'])
        for n in (10006,16384,30030,65536,100000,100002,120120,210210,300306,510510):
            for k in [1,2]:
                print(n,k,flush=True)
                for row in rows(n,k):writer.writerow(row)
                file.flush()

