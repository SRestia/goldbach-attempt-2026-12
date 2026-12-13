"""Test half-level reduction, cutoff averaging, full-interval I constraints."""
from experiment import *

@njit
def scan(n,s,z,h):
    L=math.log(n)
    W=n**.2
    P=n**.29
    B=n**.48
    v=np.zeros(15)
    f=np.zeros(16,np.int64)
    primes=np.zeros(16,np.int64)
    ds=np.zeros(2048,np.int64)
    xs=np.zeros(2048)
    ds[0]=1
    xs[0]=1.
    # store p-indexed Gram matrices, first and second moments
    J=int(n**.43)+2
    gram=np.zeros((J,4,4))
    rhs=np.zeros((J,4))
    hits=np.zeros(J)
    sizes=np.zeros((J,2))
    for m in range(3,n//2,2):
        r=n-m
        if not rough(r,s,z):continue
        k=0
        t=r
        mu=1
        while t>1:
            p=int(s[t//2])
            if p==0:p=t
            t//=p
            if t%p==0:
                mu=0
                break
            f[k]=p
            k+=1
            mu=-mu
        if not mu:continue
        H=hval(r,f,k,h)
        F=mu*H
        if not s[m//2]:
            v[0]+=F*math.log(m)
            typ=0
        else:
            typ=1
            t=m
            npf=0
            D=1
            while t>1:
                p=int(s[t//2])
                if p==0:p=t
                primes[npf]=p
                npf+=1
                while not t%p:t//=p
                if p<=W:
                    end=D
                    for j in range(end):
                        if ds[j]*p<=W:
                            ds[D]=ds[j]*p
                            xs[D]=-xs[j]
                            D+=1
            if npf==1:typ=2
            v[14]+=F*math.log(primes[0])*(npf==1)
            for j in range(1,D):
                y=2.-10.*math.log(ds[j])/L
                if y<.999:
                    xs[j]*=0. if y<=.001 else (1./(1.+math.exp(1./y-1./(1.-y))))
            for ip in range(npf):
                p=primes[ip]
                lp=math.log(p)
                b=p
                while m%b==0:
                    a=m//b
                    if a==1:break
                    x=-lp*F
                    v[1]+=x
                    v[2]+=abs(x)
                    if b<=B:
                        v[3]+=x
                        v[4]+=abs(x)
                    else:
                        v[5]+=x
                        v[6]+=abs(x)
                    if a>=n**.52:
                        v[7]+=x
                        v[8]+=abs(x)
                    c=0.
                    for j in range(D):
                        if a%ds[j]==0:c+=xs[j]
                    v[9]+=x*c
                    v[10]+=abs(x*c)
                    if b>P:
                        v[11]+=x*c
                        v[12]+=abs(x*c)
                    if a<=1 or b>m//p:break
                    b*=p
        if k==2 and f[0]<=n**.43 and .005*n<m<.495*n and typ!=2:
            p=f[0]
            l=math.log(m/n)
            y=math.log(r/n)
            # Equivalent span to (1, log m, 1/log r, log m/log r).
            w=(L/math.log(r))
            wv=(w,w*l,w*y,w*y*l)
            sizes[p,typ]+=1.
            if typ==0:
                hits[p]+=H*math.log(m)
                for i in range(4):rhs[p,i]+=wv[i]
            else:
                for i in range(4):
                    for j in range(4):gram[p,i,j]+=wv[i]*wv[j]
    return v,gram,rhs,hits,sizes

def solve(n,G,R,H,sizes):
    # For any allowed m the following interval estimate bounds |c . wv|.
    ax=np.linspace(.005,.495,501)
    l=np.log(ax)
    y=np.log1p(-ax)
    W=np.array([np.ones(len(l)),l,y,l*y]).T
    gain=bad=err=mx=pn=0.
    for p in np.flatnonzero(H>0):
        try:c=np.linalg.solve(G[p],R[p])
        except np.linalg.LinAlgError:
            bad+=H[p]
            continue
        a=W@c
        # bilinear polynomial on rectangles in l,y (include crossed corners)
        cross=np.column_stack([a[:-1],a[1:],c[0]+c[1]*l[:-1]+c[2]*y[1:]+c[3]*l[:-1]*y[1:],
                               c[0]+c[1]*l[1:]+c[2]*y[:-1]+c[3]*l[1:]*y[:-1]])
        upper=abs(cross).max()*math.log(n)/math.log(n/2)
        error=np.max(abs(G[p]@c-R[p]))
        if upper<.999 and error<1e-5:
            gain+=H[p]
            pn+=1
            err=max(err,error)
            mx=max(mx,upper)
        else:bad+=H[p]
    return gain,bad,err,mx,pn

if __name__=='__main__':
    ns=list(map(int,sys.argv[1:]))
    start=time.time()
    s=sieve(max(ns))
    print('N B T abs bSmall absSmall bLarge absLarge aLarge absA allSmooth absSmooth core absCore zero power gain dropped err maxBound groups shadow seconds',flush=True)
    for n in ns:
        y,z,norm,M=params(n)
        v,*data=scan(n,s,z,1/32)
        gain,bad,err,mx,pn=solve(n,*data)
        print(n,*('%.11g'%x for x in [*(v/M),gain/M,bad/M,err,mx,pn,(gain+v[1])/M,time.time()-start]),flush=True)
