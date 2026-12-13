"""Audit WB4_02. Run with D:/anaconda/python.exe -B audit.py, single threaded."""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[key]="1"
from pathlib import Path
import csv, math, runpy
import numpy as np
from functools import lru_cache
orig=runpy.run_path(str(Path('../../../白板4/ws/WB4_02/check.py')))
S=orig['S']
def sieve(n):
    v=np.zeros(n+1,np.int8)
    sp=np.zeros(n+1,np.int32)
    sf=np.ones(n+1,bool)
    for p in range(2,n+1):
        if not sp[p]:
            sp[p::p]=p
            d=p
            if p*p<=n: sf[p*p::p*p]=False
            while d<=n:
                v[d::d]+=1
                d*=p
    assert sf[1155] and not sf[45] and v[1155]==4 and v[45]==3
    return v,sp,sf

def counts(n):
    # Half, no central point, clear non-coprime by prime divisors of n.
    stop=n//2
    w=v[3:stop:2]+v[n-3:stop:-2]
    d=n
    while d>1:
        p=int(sp[d])
        if p>2: w[(p-3)//2::p]=0
        while d%p==0: d//=p
    c=np.bincount(w,minlength=32)
    c[0]=0
    return 2*c

def diag(c,k=512):
    c=np.atleast_2d(c)
    t=(np.arange(k)+.5)*np.pi/k
    u=2*np.sin(t/2)**2
    w=c/c.sum(axis=1,keepdims=True)
    f=np.abs(w@np.exp(1j*np.outer(np.arange(w.shape[1]),t)))
    a=w@np.arange(w.shape[1])-2
    with np.errstate(divide='ignore'):
        return np.maximum(0,a[:,None]+np.log(f)/u-.75*(2-u)).mean(axis=1)

def scan():
    for lo,hi in [(500,9998),(10000,99998),(100000,199998),(200000,400000)]:
        ns=np.arange(lo,hi+1,2)
        cs=np.array([counts(int(n)) for n in ns])
        est=np.concatenate([diag(j) for j in np.array_split(cs,1+len(ns)//2048)])
        top=est.argsort()[-8:][::-1]
        print(lo,hi,len(ns),sum(est>.125),sum(est>.25),list(zip(ns[top].tolist(),est[top].tolist())),flush=True)
        yield ns,cs,est

# Coarse upper certificates, batched. 2^25 * M^2 < 2^61 for our dense scan.
Q=2**25
R=2**16
@lru_cache(None)
def lookup():
    # For f/Q, j chosen to put y=f*2^j/Q in [1/2,1].
    return np.array([orig['neglog'](max(b,R//2)*(S//R))//(S//Q) for b in range(R+1)],np.int64)

@lru_cache(None)
def mesh(k):
    tab=orig['cos_bounds'](k)
    top=np.array([-((-b)//(S//Q)) for a,b in tab+tab[-2:0:-1]],np.int64)
    u=np.array([Q-a//(S//Q) for a,b in tab[1:]],np.int64)
    return top[np.outer(np.arange(32),np.arange(k+1))%(2*k)],u

def coarse(c,k):
    assert c.shape[1]==32 and c.min()>=0
    m=c.sum(axis=1)[:,None]
    assert m.max()<=5100000
    w=m*m
    a=-((-(c@(np.arange(32)-2))[:,None]*Q)//m)
    r=np.array([(c[:,:32-j]*c[:,j:]).sum(axis=1) for j in range(32)]).T
    var=-((-(r@(np.arange(32)**2))[:,None])//w)
    err=(10*var*Q+4*k*k-1)//(4*k*k)
    r[:,1:]*=2
    tri,u=mesh(k)
    if m.max()<=200000:
        f=-((-(r@tri))//w)
    else:
        # Drop low bits before forming dot products. Omitted terms cost
        # at most 32*Q in the rescaled numerator, since |cos| <= 1.
        den=w//256
        assert den.min()>0
        num=(r//256)@tri+32*Q
        f=-((-np.maximum(0,num))//den)
    f=np.clip(np.maximum(f[:,1:],f[:,:-1])+err,1,Q)
    j=np.searchsorted(1<<np.arange(26),f,side='right')
    j=np.maximum(0,25-j)
    b=((f<<j)+(Q//R)-1)//(Q//R)
    log=j*(orig['LN2']//(S//Q))+lookup()[b]
    excess=np.maximum(0,a-log*Q//(2*u)-3*(2*Q-u)//4)
    return (excess.sum(axis=1)*1000000+k*Q-1)//(k*Q)

def interval(c,k=8192):
    c=list(map(int,c))
    while c[-1]==0: c.pop()
    m=sum(c)
    d=orig['ceildiv']
    r=[sum(x*y for x,y in zip(c,c[h:])) for h in range(len(c))]
    var=sum(h*h*x for h,x in enumerate(r))
    err=d(10*S*var,4*k*k*m*m)
    a=sum((i-2)*x for i,x in enumerate(c))*S
    tab=orig['cos_bounds'](k)
    trig=tab+tab[-2:0:-1]
    def point(i):
        p=2*sum(x*trig[(i*j)%(2*k)][0] for j,x in enumerate(r))-r[0]*S
        q=2*sum(x*trig[(i*j)%(2*k)][1] for j,x in enumerate(r))-r[0]*S
        return p//(m*m),d(q,m*m)
    l=h=S
    lo=hi=0
    for i in range(1,k+1):
        x,y=point(i)
        f=min(x,l)-err
        u=S-tab[i-1][1]
        if u>0 and f>0:
            # Error of neglog is below 10000 units (see report).
            lo+=max(0,a//m-d((orig['neglog'](f)+10000)*S,2*u)-d(3*(2*S-u),4))
        f=min(S,max(h,y)+err)
        u=S-tab[i][0]
        hi+=max(0,d(a,m)-orig['neglog'](f)*S//(2*u)-3*(2*S-u)//4)
        l,h=x,y
    return lo*10**6//(S*k),d(hi*10**6,S*k)

def dense():
    with open('scan.csv','w',newline='') as out:
        writer=csv.writer(out)
        writer.writerow(['N','M','ordered_pairs','mid512','lower_ppm','upper_ppm','cells'])
        for ns,cs,est in scan():
            m=cs.sum(axis=1)
            low=np.zeros(len(ns),dtype=np.int64)
            high=np.full_like(low,10**8)
            cells=np.zeros_like(low)
            cut=int(est.max()*10**6)-800
            for k in (256,1024,4096):
                ix=np.flatnonzero(high>=min(cut,250000))
                print(k,len(ix),flush=True)
                for start in range(0,len(ix),max(8,2**18//k)):
                    ii=ix[start:start+max(8,2**18//k)]
                    high[ii]=coarse(cs[ii],k)
                    cells[ii]=k
                    assert np.all(high[ii]>=est[ii]*1e6-1)
            for i in np.flatnonzero(high>=min(cut,250000)):
                k=8192
                while True:
                    low[i],high[i]=interval(cs[i],k)
                    if low[i]>250000 or high[i]<250000: break
                    k*=2
                cells[i]=k
            i=est.argmax()
            low[i],high[i]=interval(cs[i],32768)
            cells[i]=32768
            print('WIN',ns[i],low[i],high[i],'other <=',np.delete(high,i).max(),'over 250k',sum(low>250000),sum(high>=250000),flush=True)
            assert low[i]>np.delete(high,i).max()
            for row in zip(ns,m,cs[:,2],est,low,high,cells): writer.writerow(row)
            out.flush()

def models(n):
    x=np.arange(3,n//2,2)
    x=x[np.gcd(x,n)==1]
    i,j=v[x],v[n-x]
    d=i+j
    def cnt(mask):
        return np.bincount(d[mask],minlength=32)*2
    c=counts(n)
    assert np.array_equal(cnt(slice(None)),c)
    yield 'true',c
    for factor in (0,2):
        b=c.copy()
        b[2]*=factor
        yield 'V'+str(factor),b
    for name,mask in [('OM',np.ones(len(x),bool)),('SF',sf[x]&sf[n-x])]:
        t=np.zeros((32,32),dtype=np.int64)
        np.add.at(t,(i[mask],j[mask]),1)
        t=t+t.T
        b=np.array([1,-2,1])
        r=np.outer(b,b)
        # 8 times the base table, cell perturbation 4*min(t/|r|) r.
        a=int(np.min(t[2:5,2:5]*(4//np.abs(r))))
        for sign in (1,-1):
            w=8*c
            w[4:9]+=sign*a*np.convolve(b,b)
            assert np.all(np.abs(a*r)<=4*t[2:5,2:5])
            assert (w-8*c)@np.arange(32)==0 and w.sum()==8*c.sum() and w[2]==8*c[2]
            yield name+('+' if sign==1 else '-'),w
    rng=np.random.default_rng(20261212+n)
    pa=(i==1)&(j==1)
    single=(i==1)^(j==1)
    base=cnt((i>1)&(j>1))
    kept=cnt(single & (rng.integers(0,2,len(d))==1))
    yes=cnt(pa & (rng.integers(0,4,len(d))==3))
    yield 'half',base+2*kept+4*yes
    yield 'U',base+2*kept
    yield 'selberg',cnt(i%2==0)+cnt(j%2==0)
    yield 'reflect',cnt(d%2==1)

def oldsamples():
    old=[500,1000,2000,5000,10000,30030,50000,100000,100002,100004,200000,500000,1000000,1000002,1000004,2000000,5000000,10000000]
    ns=old+[2*(50001+7919*j) for j in range(128)]
    with open('original.csv','w',newline='') as out:
        w=csv.writer(out)
        w.writerow(['set','N','M','ordered_pairs','upper2048_ppm','mid16384'])
        scores=[]
        for h,n in enumerate(ns):
            c=counts(n).tolist()
            while c[-1]==0:c.pop()
            b=sum(orig['cert'](c,2048))
            scores.append((b,n))
            w.writerow(['pilot' if h<18 else 'validation',n,sum(c),c[2],b,orig['midpoint'](c)])
    print('original',len(set(ns)),max(scores[:18]),max(scores[18:]),flush=True)

def experiments(ns,k=8192):
    with open('controls.csv','w',newline='') as out:
        w=csv.writer(out)
        w.writerow(['N','model','M_scaled','pairs_scaled','Bmid16384','lo_ppm','hi_ppm','counts_D2_onward'])
        for n in ns:
            res=[]
            for name,c in models(n):
                lo,hi=interval(c,k)
                b=diag(c,16384)[0]
                assert lo<=b*1e6<=hi
                res.append((name,lo,hi))
                w.writerow([n,name,c.sum(),c[2],b,lo,hi,' '.join(map(str,np.trim_zeros(c[2:],'b')))])
            print(n,res,flush=True)
            out.flush()

def more():
    with open('large.csv','w',newline='') as out:
        w=csv.writer(out)
        w.writerow(['N','M','ordered_pairs','mid1024','lo_ppm','hi_ppm'])
        for start,size in [(1000000,4096),(10000000,512)]:
            ns=range(start,start+2*size,2)
            cs=np.stack([counts(n) for n in ns])
            est=np.concatenate([diag(a,1024) for a in np.array_split(cs,4)])
            winner=int(est.argmax())
            lo=np.zeros(size,dtype=np.int64)
            hi=np.full_like(lo,10**8)
            for k in (512,2048,8192):
                ix=np.flatnonzero(hi>=min(125000,est.max()*1e6-500))
                for batch in np.array_split(ix,1+len(ix)*k//2**18):
                    if len(batch): hi[batch]=coarse(cs[batch],k)
            for i in np.flatnonzero(hi>=min(125000,est.max()*1e6-500)):
                lo[i],hi[i]=interval(cs[i],32768)
            print('large',start,size,ns[winner],est.max(),lo[winner],hi[winner],np.delete(hi,winner).max(),sum(lo>125000),sum(hi>=125000),flush=True)
            assert lo[winner]>np.delete(hi,winner).max()
            assert np.all(hi>=est*1e6-1)
            for i,n in enumerate(ns):
                w.writerow([n,cs[i].sum(),cs[i,2],est[i],lo[i],hi[i]])

def compare():
    # OMS §2.1, actual marginal and actual joint polynomial after the perturbation.
    from numpy.polynomial import Polynomial as Poly
    with open('controls.csv') as src,open('compare.csv','w',newline='') as out:
        w=csv.writer(out)
        w.writerow(['N','model','WB_lo_ppm','WB_hi_ppm','X_oms_float','fft_error'])
        last=0
        for row in csv.DictReader(src):
            n=int(row['N'])
            if row['model'] not in ['true','OM+','OM-','SF+','SF-']: continue
            if n!=last:
                x=np.arange(3,n-1,2)
                x=x[np.gcd(x,n)==1]
                A=Poly(np.bincount(v[x]-1)/len(x))
                rho=A(0)
                K=Poly([1.])
                for p in range(3,98,2):
                    if sp[p]==p and n%p: K*=1-Poly([1,-1])**2/(p-1)**2
                J=math.ceil(math.log(35000*(1+math.log(n))**6)/math.log(4/3))
                expo=np.r_[1.,np.cumprod(np.log(rho)/np.arange(1,J+1))]/rho
                last=n
            Z=Poly(np.fromstring(row['counts_D2_onward'],sep=' ')/int(row['M_scaled']))
            P=Z-A*A*K
            vec=np.convolve(P(Poly([.5,.5])).coef,expo)[:J+1]
            vec[::2]=0
            tr=2*Poly(vec)(Poly([-.75,.25])).coef/K(0)
            z=(1+np.exp(2j*np.pi*np.arange(512)/512))/8
            def val(x): return rho**(2*(x-1))*P(x)
            test=np.fft.fft(val(z)-val(1-z))/512/K(0)
            error=np.abs(test-np.pad(tr,(0,512-len(tr)))).sum()
            assert error<1e-9
            w.writerow([n,row['model'],row['lo_ppm'],row['hi_ppm'],np.abs(tr).sum(),error])

def verify():
    def omega_by_trial(a):
        t=0
        p=2
        while p*p<=a:
            while a%p==0:
                a//=p
                t+=1
            p+=1
        return t+(a>1)
    ns=[2656,10448,139834,217318,258382]
    for n in ns:
        independent=np.bincount([omega_by_trial(i)+omega_by_trial(n-i) for i in range(2,n-1)
                                if math.gcd(i,n)==1],minlength=32)
        assert np.array_equal(independent,counts(n))
    for n in [1048576,10000000]:
        assert np.array_equal(np.trim_zeros(counts(n),'b'),orig['counts'](n,v))
    print('independent counts verified',flush=True)

if __name__=='__main__':
    v,sp,sf=sieve(10001024)
    verify()
    more()
    oldsamples()
    dense()
    experiments([2656,10448,139834,217318,258382,1000000,1048576,10000000])
    compare()
