"""Two-power tests, pointwise cap L. Project with folded sums, report an independent FFT check."""
import time, csv
from measure import np, m, njit, ps0, segment, constants, a, d, beta, win
from measure import J as integral
names=['true','C5','C6','C8','cap','cap1','cap2','cap3','J1','bal','bal_ind']
@njit
def run(n,L,q,ps,fa,fd,ns):
    np.random.seed(n+614)
    fg=np.zeros((ns,2,q//2))
    tt=np.zeros((ns,6))
    for start in range(1,n//2,65536):
        size=min(32768,(n//2-start+1)//2)
        l=segment(start,size,ps,fa,fd,L,n**.00001)
        r=segment(n-start-2*(size-1),size,ps,fa,fd,L,n**.00001)
        block=np.zeros_like(tt)
        for i in range(size):
            b=start+2*i
            if b==1:continue
            j=size-i-1
            w=win(b/n)
            t=(b%q)//2
            u=q//2-1-t
            v=min(l[2][i],r[2][j])
            ok=v>=2 and l[4][i] and r[4][j]
            x,y=l[0][i]*w,r[0][j]*w
            X,Y=l[1][i]*w,r[1][j]*w
            P=x*y-beta*X*Y
            rand=np.random.random() if ok else 1.
            rand2=np.random.random() if ok else 1.
            for h in range(ns):
                c=1.
                if ok:
                    if h==1:c=5.
                    if h==2:c=6.
                    if h==3:c=8.
                    if 4<=h<=7 and v>=h-2:c=L/max(l[1][i],r[1][j])
                    if h==8 and v>=3:c=32768.
                    if h>=9 and max(l[1][i],r[1][j])<=L/16:c=16.
                f=c*(rand<1/c) if c>1 else 1.
                g=c*(rand2<1/c) if c>1 and h==10 else f
                fg[h,0,t]+=x*f
                fg[h,0,u]+=y*g
                fg[h,1,t]+=X*f
                fg[h,1,u]+=Y*g
                block[h,0]+=2*f*g*P
                block[h,1]+=2*(1 if h==10 else c)*P
                block[h,2]+=int(c>1.)
                block[h,3]+=int(c>1. and f>0 and g>0)
                block[h,4]+=X*X*f*f+Y*Y*g*g
                block[h,5]=max(block[h,5],f*l[1][i]/L,g*r[1][j]/L)
        tt[:,:5]+=block[:,:5]
        for h in range(ns):tt[h,5]=max(tt[h,5],block[h,5])
    return tt,fg

def experiments():
    with open('bounded.csv','w',newline='') as file:
        out=csv.writer(file)
        out.writerow('N case T expectedT modified selected Ud maxAd_over_L low_diff H margin'.split())
        for k in [20,22,24,25,26,27,28,29,30]:
            n=2**k
            L,s,phi,q=constants(n)
            ps=ps0[ps0<=m.isqrt(n)]
            x=np.log(ps)/L
            t,fg=run(n,L,q,ps,-np.expm1(-a*x),-np.expm1(-d*x),len(names))
            lo=(fg*fg[:,:,::-1]).sum(axis=2)*(q/n)/(s*n)
            diff=lo[:,0]-beta*lo[:,1]
            t[:,[0,1,4]]/=n*s
            H=t[:,0]-diff
            for i,key in enumerate(names):
                out.writerow([n,key,*t[i],diff[i],H[i],H[i]-.30+(1-beta)*2*integral**2/s])
            file.flush()
            print(k,round(time.monotonic()-now,2),H.round(5),flush=True)

def fft_verify():
    prior=list(csv.DictReader(open('nodes.csv')))
    powers={int(r['N']):r for r in prior if r['model']=='true'}
    for k in [14,16,18,20,22]:
        n=2**k
        L,s,phi,q=constants(n)
        idx=np.empty(n//4,dtype=np.int32)
        v=1
        for i in range(n//4):
            idx[i]=v//2
            v=v*5%n
        assert len(np.unique(idx))==n//4 and v==1
        sieve=np.ones(n//2,bool)
        sieve[0]=False
        fac=np.vstack([np.full(n//2,L/u) for u in (a,d)])
        for i in range(1,n//2):
            if not sieve[i]:continue
            p=2*i+1
            sieve[i+p::p]=False
            for ar,u in zip(fac,(a,d)):
                ar[i::p]*=1-p**(-u/L)
        fac[:,0]=fac[:,-1]=0
        lowstep=n//q
        err=[]
        for ar,key in zip(fac,['a','d']):
            plus=ar[idx]+ar[::-1][idx]
            minus=ar[idx]-ar[::-1][idx]
            diff=(np.abs(np.fft.fft(plus))**2-np.abs(np.fft.fft(minus))**2)/(s*n*phi)
            h=diff.sum()-diff[::lowstep].sum()
            err.append(abs(h-float(powers[n]['H'+key])))
        print('FFT',k,max(err),flush=True)
        assert max(err)<1.e-9
    for n in (30030,510510):
        L,s,phi,q=constants(n)
        ar=np.arange(1,n)
        units=(np.gcd(ar,n)==1)
        units[0]=units[-1]=False
        sieve=np.ones(n+1,bool)
        for u,key in zip((a,d),('a','d')):
            values=np.full(n-1,L/u)
            sieve[:]=True
            for p in range(2,n):
                if not sieve[p]:continue
                sieve[2*p::p]=False
                values[p-1::p]*=1-p**(-u/L)
            h=(values*values[::-1])[units].sum()/(s*n)
            assert abs(h-float(powers[n]['H'+key]))<1.e-9
    print('two nonpowers verified',flush=True)

if __name__=='__main__':
    now=time.monotonic()
    fft_verify()
    experiments()
