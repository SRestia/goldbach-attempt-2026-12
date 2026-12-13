"""DA1: segmented, single-threaded K10 test. Python -B check.py."""
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMBA_NUM_THREADS"):
    os.environ[key] = "1"
import math, csv
import numpy as np
from numba import njit

@njit
def sign(p,n):
    # SplitMix64, deterministic pseudo-independent coins
    u=np.uint64(n)*np.uint64(0xd1342543de82ef95)+np.uint64(p)
    u=(u^(u>>np.uint64(30)))*np.uint64(0xbf58476d1ce4e5b9)
    u=(u^(u>>np.uint64(27)))*np.uint64(0x94d049bb133111eb)
    return 1 if (u^(u>>np.uint64(31)))&np.uint64(1) else -1

@njit
def measure(n,primes,hs):
    # odd m=lo+2*i, odd r=top-2*i. Factor r by linked lists of hits.
    K=131072
    out=np.zeros((len(hs),4,22))
    composite=np.empty(K,np.uint8)
    head=np.empty(K,np.int32)
    link=np.empty(10*K,np.int32)
    factor=np.empty(10*K,np.int32)
    fac=np.empty(12,np.int64)
    ds=np.empty(2048,np.int64)
    mus=np.empty(2048,np.int64)
    hj=np.empty((len(hs),16))
    gg=np.empty(len(hs))
    err=0.
    for lo in range(1,n//2,2*K):
        top=n-lo
        count=min(K,(n//2-lo+1)//2)
        head[:count]=-1
        composite[:count]=0
        size=0
        for p in primes:
            if p*p>top: break
            if p==2: continue
            a=(-lo)%p
            if a%2: a+=p
            if lo+a==p: a+=2*p
            for i in range(a//2,count,p):
                composite[i]=1
            a=top%p
            if a%2: a+=p
            for i in range(a//2,count,p):
                assert size<len(link)
                link[size]=head[i]
                head[i]=size
                factor[size]=p
                size+=1
        # extra row for m=2
        for i in range(-1 if lo==1 else 0,count):
            if i>=0 and (composite[i] or lo+2*i==1): continue
            m=2 if i<0 else lo+2*i
            r=n-m
            b=r
            nf=0
            if i<0:
                for p in primes:
                    if p*p>b: break
                    if b%p==0:
                        b//=p
                        if b%p==0:
                            b=0
                            break
                        fac[nf]=p
                        nf+=1
            else:
                ix=head[i]
                while ix>=0:
                    p=factor[ix]
                    b//=p
                    if b%p==0:
                        b=0
                        break
                    fac[nf]=p
                    nf+=1
                    ix=link[ix]
            if not b: continue
            if b>1:
                fac[nf]=b
                nf+=1
            assert nf<=10
            ds[0]=1
            mus[0]=1
            chi=1
            for j in range(nf):
                p=fac[j]
                chi*=sign(p,n)
                for k in range(1<<j):
                    ds[k+(1<<j)]=p*ds[k]
                    mus[k+(1<<j)]=-mus[k]
            assert ds[(1<<nf)-1]==r
            mu=1 if nf%2==0 else -1
            left=sign(m,n)
            # A composite r has all its prime factors < n/2.
            u=-left if nf==1 else chi
            src=(1,1+left,1+left,1)
            cr=(1,1+u,1+chi,1+mu)
            lm=math.log(m)
            lr=math.log(r)
            hj[:,:]=0.
            gg[:]=0.
            for k in range(1<<nf):
                d=ds[k]
                if d*d>r: continue
                j=0
                while (2<<j)<=d: j+=1
                t=.5-math.log(d)/lr
                for a in range(len(hs)):
                    s=t/hs[a]-1.
                    f=t if s>=1 else 0.
                    if 0<s<1:
                        f=t/(1+math.exp(min(700.,1/s-1/(1-s))))
                    hj[a,j]+=mus[k]*f
                    gg[a]+=(mus[k]-mus[(1<<nf)-1-k])*(t-f)
            for a in range(len(hs)):
                H=0.
                for j in range(16): H+=hj[a,j]
                err=max(err,abs((1-mu)*H+gg[a]-int(nf==1)))
                for c in range(4):
                    w=lm*src[c]
                    tw=w*(1-(1-mu)*cr[c])
                    for j in range(16):
                        out[a,c,j]+=tw*hj[a,j]
                    out[a,c,16]+=w*H
                    out[a,c,17]+=w*cr[c]*abs(gg[a])
                    out[a,c,18]+=w*cr[c]*gg[a]
                    out[a,c,19]+=w*cr[c]*int(nf==1)
                    out[a,c,20]+=tw
                    out[a,c,21]+=w
    return out,err

def independent_pairs(n,ps):
    # Both endpoints odd, plain segmented Eratosthenes. 2 cannot pair.
    total=0.
    for lo in range(1,n//2,2**23):
        a=np.ones(min(2**22,(n//2-lo+1)//2),bool)
        if lo==1: a[0]=False
        for p in ps[1:]:
            if p*p>n: break
            j=(-lo)%p
            if j%2: j+=p
            if lo+j==p: j+=2*p
            a[j//2::p]=False
            j=(n-lo)%p
            if j%2: j+=p
            a[j//2::p]=False
        total+=np.log(lo+2*np.flatnonzero(a)).sum()
    return total

def audit(ps,hs):
    # Exhaustive, unsegmented, without the complementary divisor identity
    for n in (10000,10002,30030):
        mu=np.ones(n,np.int8)
        chi=np.ones(n,np.int8)
        for p in ps[ps<n]:
            mu[p::p]*=-1
            mu[p*p::p*p]=0
            chi[p::p]*=sign(p,n)
        raw,err=measure(n,ps,hs)
        assert err<1e-12
        enumerated=np.zeros_like(raw)
        for m in ps[ps<n//2]:
            r=n-m
            if not mu[r]: continue
            c=sign(m,n)
            prime=bool(np.any(ps[:np.searchsorted(ps,n)]==r))
            weights=math.log(m)*np.array([1,1+c,1+c,1])
            mod=np.array([1,1-c if prime else 1+chi[r],1+chi[r],1+mu[r]])
            twist=weights*(1-(1-mu[r])*mod)
            div=np.arange(1,r+1)
            div=div[r%div==0]
            x=np.log(div)/math.log(r)
            bins=np.floor(np.log2(div)).astype(int)
            for a,h in enumerate(hs):
                def f(t):
                    v=np.clip(t/h-1,1e-7,1-1e-7)
                    return t/(1+np.exp(np.clip(1/v-1/(1-v),-700,700)))
                z=.5-x
                H=np.bincount(bins,mu[div]*f(z),minlength=16)
                G=mu[div]@(z-f(z)+f(-z))
                enumerated[a,:,:16]+=twist[:,None]*H
                enumerated[a,:,16:]+=np.stack([weights*H.sum(),weights*mod*abs(G),
                    weights*mod*G,weights*mod*prime,twist,weights],axis=1)
        assert np.max(abs(enumerated-raw))<1e-8
        print("audit",n,np.max(abs(enumerated-raw)),flush=True)

def main():
    import time
    start=time.time()
    sieve=np.ones(3000001,bool)
    sieve[:2]=False
    for p in range(2,math.isqrt(len(sieve))+1):
        if sieve[p]: sieve[p*p::p]=False
    ps=np.flatnonzero(sieve)
    c2=math.prod(1-1/(int(p)-1)**2 for p in ps[1:])
    hs=np.array([1/16,1/32,1/128])
    audit(ps,hs)
    with open("blocks.csv","w",encoding="utf-8",newline="") as file:
        writer=csv.writer(file)
        writer.writerow("N inv_h model S M O_M E_M G_M pairs_M Y_M sf_M D_M T_M margin max_id_error".split()+
                        [f"T{j}_M" for j in range(16)]+[f"D{j}_M" for j in range(16)])
        for k in (24,27,30):
            for n in (2**k,510510*2**(k-19)):
                series=2*c2*math.prod((p-1)/(p-2) for p in (3,5,7,11,13,17) if n%p==0)
                M=series*n/(2*math.log(n))
                res,err=measure(n,ps,hs)
                assert err<1e-12
                diff=abs(independent_pairs(n,ps)-res[0,0,19])/M
                assert diff<1e-9
                print(n,series,err,diff,round(time.time()-start,2),flush=True)
                for h,group in zip(hs,res/M):
                    for name,row in zip(("true","U","iid","Selberg"),group):
                        blocks=row[:16]
                        O,E,G,R,Y,sf=row[16:]
                        D=sum(abs(blocks))
                        T=sum(blocks)
                        assert abs(O-T+G-R)<2e-9 and Y==2*blocks[0]
                        if name in ("U","Selberg"): assert R==0
                        writer.writerow([n,round(1/h),name,series,M,O,E,G,R,Y,sf,D,T,.5-D,err,*blocks,*abs(blocks)])
                        if h==1/32: print(name, D,E,R,flush=True)
                file.flush()

if __name__=="__main__":
    main()
