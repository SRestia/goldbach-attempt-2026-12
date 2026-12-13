"""GA2R. D:/anaconda/python.exe -B scan.py > scan.txt (UTF-8)."""
import os
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
from math import isqrt, log
import numpy as np
from scipy.fft import rfft, irfft, next_fast_len

def root(n, a):
    x = round(n**(1/a))
    while x**a > n: x -= 1
    while (x+1)**a <= n: x += 1
    return x

def h(n):
    return root(int(n)**7, 8)

def nondivisor_cutoffs(n):
    return tuple(root(int(n)-1, t) for t in (8, 6, 3))

def small_primes(n):
    p = np.ones(n+1, bool)
    p[:2] = False
    for d in range(2, isqrt(n)+1):
        if p[d]: p[d*d::d] = False
    return np.flatnonzero(p).tolist()

# Truncate the twin product. The omitted relative error is < 1/999998.
pr = small_primes(2**22)
cut = np.array(pr[:1000])
base = 2*np.prod(1-1/(np.asarray(pr[1:],float)-1)**2)

def B(n):
    b = base*n/log(n)**2
    t = n
    while t % 2 == 0: t //= 2
    for p in pr[1:]:
        if p*p > t: break
        if t%p == 0:
            b *= (p-1)/(p-2)
            while t%p == 0: t //= p
    if t>1: b *= (t-1)/(t-2)
    return b

class Odd:
    # Index i represents 2*i+1. All relevant supports are odd.
    def __init__(self,n):
        self.n = n
        rem = np.arange(1,n+1,2,dtype=np.int32)
        om = np.zeros(len(rem),np.int8)
        for p in pr[1:]:
            if p*p>n: break
            d = p
            while d<=n:
                rem[d//2::d] //= p
                om[d//2::d] += 1
                d *= p
        om += rem>1
        self.om = om
        self.P = om==1
        self.sign = 1-2*(om%2)
        self.key = None
    def set(self,n):
        z,v,y = nondivisor_cutoffs(n)
        assert y < cut[-1]
        key = tuple(np.searchsorted(cut,x,side='right') for x in (z,v,y))
        if self.key == key: return
        self.key = key
        r8 = np.ones(len(self.om),bool)
        r6 = r8.copy()
        w = np.full(len(r8),2,np.int8)
        for p in pr[1:key[-1]]:
            if p<=v: r6[p//2::p]=False
            if p<=z: r8[p//2::p]=False
            else:
                d = p
                while d<=self.n:
                    w[d//2::d] -= 1
                    d *= p
        w[~r8]=0
        self.r6,self.w,self.J = r6,w,(w==1)&(self.om==3)
        self.a = (self.P,w*self.sign,r6*self.sign,self.J)
    def point(self,n):
        self.set(n)
        l = (h(n)+1)//2
        s = slice(l,n//2-l)
        p,u,v,j = (a[s] for a in self.a)
        w,r,om = (a[s] for a in (self.w,self.r6,self.om))
        x = np.flatnonzero(p)
        y = np.flatnonzero(j)
        a2,x2,g,t = (int(a[::-1][x].sum()) for a in (w,u,p,j))
        d,Y,t2 = (int(a[::-1][y].sum()) for a in (r,v,p))
        e1,e2 = 2*g+t-(a2-x2)//2,(d-Y)//2-t
        assert t==t2 and e1>=0 and e2>=0
        assert e1==int(np.maximum(-w[::-1][x],0)[om[::-1][x]%2==1].sum())
        # donors, unrestricted except for P,J on both sides
        donors = int(((om==3)&(w==0)&r&~p[::-1]&~j[::-1]).sum())
        need = (d+Y)//2
        b=B(n)
        print('N A2 D X2 Y G T E1 E2 need donors B F/B swapped/B',
              n,a2,d,x2,Y,g,t,e1,e2,need,donors,round(b,5),
              round((x2-Y)/(2*b),8),round(((x2-Y)/2+min(need,donors))/b,8),flush=True)
        return x2-Y
    def controls(self,n):
        self.set(n)
        l = (h(n)+1)//2
        s = slice(l,n//2-l)
        p,u,v,j = (a[s] for a in self.a)
        x = np.flatnonzero(p)
        rev = len(p)-1-x
        rng = np.random.default_rng(n)
        for mode in ('U','half'):
            c = np.zeros(len(p),np.int8)
            c[x] = 2*rng.integers(0,2,len(x),dtype=np.int8)
            if mode=='U':
                pair = x[(x<rev)&p[rev]]
                c[len(p)-1-pair] = 2-c[pair]
                c[x[x==rev]]=0
            w=self.w[s]
            # On primes use lambda_c=1-2c. Other labels unchanged.
            X2 = int((c[x]*(u[rev]+4*(p[rev]-c[rev]))).sum())
            Y = int((v[::-1][j]).sum()+2*(1-c[x][j[rev]]).sum())
            G = int((c[x]*c[rev]).sum())
            A2 = int((c[x]*w[rev]).sum())
            D = int(self.r6[s][::-1][j].sum())
            assert 4*G >= A2-D-X2+Y
            print('control',mode,n,'G A/B D/B F/B',G,*[round(f/B(n),7) for f in (A2/2,D,(X2-Y)/2)])
        # Multiply all brackets by 1+lambda(r), where r is the second slot
        print('control selberg',n,'F/B',round(float((u[rev]+self.w[s][rev]).sum())/(2*B(n)),7))

def scan(lo,hi,step=40000):
    obj = Odd(hi)
    cuts={lo,hi+2}
    for p in pr[1:]:
        if p**3>hi: break
        for a in (3,6,8):
            if lo<=p**a<hi: cuts.add(p**a+1)
    cuts=sorted(cuts)
    f = np.empty((hi-lo)//2+1,np.int32)
    err=0
    for first,last in zip(cuts,cuts[1:]):
        obj.set(first)
        for low in range(first,last,step):
            high=min(last,low+step)-2
            # cyclic wrap cannot reach the requested coefficients
            l=(h(low)+1)//2
            end=high//2-l
            k=low//2-1-2*l
            length=next_fast_len(2*(end-l)-1-k,real=True)
            p,u,v,j = obj.a
            def fft(a): return rfft(a[l:end].astype(float),length)
            vals=irfft(fft(p)*fft(u)-fft(v)*fft(j),length)[k:end-l]
            rounded=np.rint(vals)
            err=max(err,float(np.max(np.abs(vals-rounded))))
            assert err < .0001
            out=rounded.astype(np.int32)
            # Subtract both endpoint strips. They are disjoint.
            assert h(high)*2<low
            for i in range(l,(h(high)+1)//2):
                a = max(low//2,(root((2*i+1)**8,7)+2)//2)
                assert (2*a)**7>=(2*i+1)**8
                src=slice(a-i-1,high//2-i)
                dst=out[a-low//2:]
                if p[i]: dst -= u[src]
                if u[i]: dst -= u[i]*p[src]
                if v[i]: dst += v[i]*j[src]
                if j[i]: dst += v[src]
            f[(low-lo)//2:(high-lo)//2+1]=out
    n=np.arange(lo,hi+1,2)
    b=base*n/np.log(n)**2
    for p in pr[1:]:
        if p>hi//2: break
        b[(-lo//2)%p::p]*=(p-1)/(p-2)
    ratios=f/(2*b)
    print('FFT maximum rounding residual',err,'closest to .05',np.min(abs(ratios-.05)))
    check=set(np.random.default_rng(13).choice(n,10).tolist())
    for a in range(lo.bit_length()-1,hi.bit_length()-1):
        sl = (n>=2**a)&(n<2**(a+1))
        m=n[sl]; q=ratios[sl]
        worst=int(m[np.argmax(q)])
        failed=m[q>.05]
        print('block',a,len(q),worst,q.max(),len(failed),int(failed[-1]) if len(failed) else '-')
        check.add(worst)
        if len(failed): check.add(int(failed[-1]))
    for x in sorted(check):
        assert obj.point(x)==f[(x-lo)//2]
        assert abs(B(x)/b[(x-lo)//2]-1)<1e-10
    for x in [int(n[np.argmax(ratios)]),2**20,hi]:
        obj.controls(x)

if __name__=='__main__':
    print('base',base)
    scan(2**16,2**21)
    scan(2**21,2**23,80000)
    for a in (20,22,24,26):
        n=2**a
        obj=Odd(n+38)
        for x in sorted([n+t for t in (-38,-2,0,2,38)]+[n//210*210]):
            obj.point(x)
        obj.controls(n)
        del obj


