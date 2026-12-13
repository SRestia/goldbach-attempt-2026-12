"""Numerical cross checks and a bounded search outside fitting samples."""
from audit import *
import contextlib,io
def check_mob(n):
    mu,p,v=probe.arithmetic(n)
    C=np.zeros(n+1); R=C.copy(); B=C.copy()
    for i in range(1,n+1):
        if v[i]:C[i::i]+=v[i]*v[1:n//i+1]
        if mu[i]:
            R[i::i]+=mu[i];B[i::i]-=mu[i]*log(i)**2
    assert R[1]==1 and np.sum(abs(R))==1
    print('B err',abs(B[1:]-v[1:]*np.log(np.arange(1,n+1))+C[1:]).max())
def manual(n):
    # independent middle integral by direct lower triangle subtraction in the joint and product table.
    L=log(n); M=n-3; p,mu,F,G=check.sieve(n)
    pair=p&p[::-1]; rng=np.random.default_rng(n); u=np.ones(M)
    u[p]=rng.integers(2,size=p.sum())*2
    left=np.flatnonzero(pair[:M//2]); u[-1-left]=2-u[left]
    if pair[M//2]:u[M//2]=0
    weights=np.array([np.ones(M),1.-pair,u])
    d=np.flatnonzero(mu[1:])+1
    counts=(n-2)//d-(d==1)
    jump=np.repeat(d,counts)
    host=(np.arange(len(jump))-np.repeat(counts.cumsum()-counts,counts)+1+(jump==1))*jump
    off=np.r_[0,np.bincount(host,minlength=n-1).cumsum()]
    allc=np.array([np.bincount(jump,weights=w[host-2],minlength=n-1)[d]*mu[d]/M for w in weights])
    jump=jump[np.argsort(host,kind='stable')]
    x=np.log(d)/L
    def kern(z):
        return check.primitive(z,1.5)*(z<1.5)-check.primitive(z,1.)*(z<1.)
    product=np.zeros(3)
    for i in range(0,len(d),256):
        j=min(len(d),i+256); m=x.searchsorted(1.5-x[i],side='right')
        if j==i or m==0:break
        y=x[:m]
        z=x[i:j,None]+y
        # only evaluate the part in support
        a,b=np.nonzero(z<1.5)
        value=kern(z[a,b])
        product+=np.array([np.sum(value*c[i+a]*c[b]) for c in allc])
    joint=np.zeros(3)
    for i in range(2,n-1,1500):
        a=np.arange(i,min(i+1500,n-1)); b=n-a
        v=off[b+1]-off[b]; k=(off[a+1]-off[a])*v
        ix=np.repeat(np.arange(len(k)),k)
        pos=np.arange(len(ix))-np.repeat(k.cumsum()-k,k)
        d1=jump[off[a[ix]]+pos//v[ix]];d2=jump[off[b[ix]]+pos%v[ix]]
        val=mu[d1]*mu[d2]*kern(np.log(d1*d2)/L)
        joint+=(weights[:,a-2]*weights[:,b-2])@np.bincount(ix,val)
    ref=np.array([row[5] for row in check.test(n)])
    print('middle discrepancy',n,max(abs(L*L*(joint/M-product)-ref)),flush=True)
if __name__=='__main__':
    check_mob(100004)
    print('slope',check.shadow_slope())
    for n in [10006,30030,65536]:manual(n)
    with open('more.csv','w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['n','model','min_delta','j','Z0','Z1','Z2'])
        for n in [*range(100000,100200,2),*range(10000,10200,2)]:
            out=io.StringIO()
            with contextlib.redirect_stdout(out):probe.check(n)
            s=out.getvalue()
            v=[n,float(s.split('/ ML [')[1].split()[0]),float(s.split('mins [')[1].split()[0]),int(s.split(' j [')[1].split()[0])]
            if n<20000:v.extend(check.test(n)[0][4:7])
            writer.writerow(v);f.flush()

