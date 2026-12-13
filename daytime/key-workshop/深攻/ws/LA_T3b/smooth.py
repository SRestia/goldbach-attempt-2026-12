"""Vaughan sum with a smooth cutoff, retaining every separate prime-power b."""
import math as M
import csv
from radial import primes, singular, step, njit, np

@njit
def data(a,n,L,z,ps,lp):
    rem=np.arange(a,a+2*n,2,dtype=np.int64)
    ptab=np.zeros((n,10),np.int64)
    ll=np.zeros((n,10))
    cnt=np.zeros(n,np.int8)
    good=np.ones(n,np.int8)
    for j in range(1,len(ps)):
        p=ps[j]
        if p*p>a+2*n-2: break
        i0=(-a)%p
        if i0%2==1: i0+=p
        for i in range(i0//2,n,p):
            ptab[i,cnt[i]]=p
            ll[i,cnt[i]]=lp[j]
            cnt[i]+=1
            v=rem[i]//p
            if p<=z or v%p==0: good[i]=0
            while v%p==0: v//=p
            rem[i]=v
    for i in range(n):
        p=rem[i]
        if p>1:
            ptab[i,cnt[i]]=p
            ll[i,cnt[i]]=M.log(p)/L
            cnt[i]+=1
            if p<=z: good[i]=0
    return ptab,ll,cnt,good

@njit
def subsets(ll,i,k,xs,sign):
    xs[0]=0.
    sign[0]=1.
    for l in range(k):
        for u in range(1<<l):
            xs[u+(1<<l)]=xs[u]+ll[i,l]
            sign[u+(1<<l)]=-sign[u]

@njit
def run(N,ps):
    L=M.log(N)
    lp=np.log(ps)/L
    z=M.exp(.35*L**.8)
    out=np.zeros(22)
    xs=np.empty(1024)
    sg=np.empty_like(xs)
    row=np.zeros(int(N**.235)+1)
    block=16384
    for m0 in range(3,N//2,2*block):
        n=min(block,(N//2-m0+1)//2)
        pl,ml,cl,ol=data(m0,n,L,z,ps,lp)
        pr,mr,cr,orr=data(N-m0-2*(n-1),n,L,z,ps,lp)
        w=np.zeros_like(out)
        for i in range(n):
            j=n-1-i
            m=m0+2*i
            h=cl[i]
            k=cr[j]
            r=N-m
            y=M.log(r)/L
            subsets(mr,j,k,xs,sg)
            D=mr[j,0] if k==1 else 0.
            Z=0.
            for u in range(1<<k):
                q=sg[u]*step((.49-xs[u])/.06)
                D-=q*(y-xs[u])
                Z+=q
            Dhalf=D+.5*Z
            subsets(ml,i,h,xs,sg)
            C=0.
            excluded=np.zeros(h)
            for u in range(1<<h):
                if xs[u]>=.26: continue
                q=sg[u]*step((.26-xs[u])/.07)
                C+=q
                for l in range(h):
                    if (u>>l)&1: excluded[l]+=q
            rough=ol[i]*orr[j]
            tag=0.
            for idx in range(h):
                if .10<ml[i,idx]<=.25: tag+=ml[i,idx]
            sig=1-2*((h+k)%2)
            if pl[i,0]==m and pr[j,0]==r: w[0]+=ml[i,0]*mr[j,0]
            for l in range(h):
                p=pl[i,l]
                b=p
                while True:
                    a=m//b
                    if a==1: break
                    c=-C+(excluded[l] if a%p else 0.)
                    term=c*ml[i,l]
                    if b>N**.235:
                        w[1]+=term*D
                        w[2]+=abs(term*D)
                        w[3]+=term*Dhalf
                        w[4]+=abs(term*Dhalf)
                        if rough:
                            w[5]+=term*D
                            w[6]+=abs(term*D)
                            w[7]+=term*Dhalf
                            w[8]+=abs(term*Dhalf)
                            w[14]+=term*D*sig*tag
                            w[15]+=term*D*sig
                            w[18]+=term*Dhalf*sig*tag
                            w[19]+=term*Dhalf*sig
                            if b>N**.73:
                                w[16]+=term*D*sig*tag
                                w[17]+=term*D*sig
                                w[20]+=term*Dhalf*sig*tag
                                w[21]+=term*Dhalf*sig
                        elif b==p: w[9]+=abs(term*D)
                    elif b>N**.12:
                        row[b]+=term*D
                        w[10]+=abs(term*D)
                        w[11]+=term*D
                        w[12]+=term*Dhalf
                    if a%p: break
                    b*=p
        out+=w
    out[13]=np.abs(row).sum()
    return out

if __name__=="__main__":
    names="N G D absD half absHalf roughD absRoughD roughHalf absRoughHalf nonroughPrimeAbs smallMass smallD smallHalf rowAbs".split()
    names+=" tag refl tagLarge reflLarge tagHalf reflHalf tagLargeHalf reflLargeHalf".split()
    with open("smooth.csv","w",newline="") as fp:
        writer=csv.writer(fp)
        writer.writerow(names)
        for N in [2**k for k in range(16,27)]+[10**6,10**7,510510,9699690,10**8]:
            result=run(N,primes(M.isqrt(N)+1))*(2*M.log(N)**2/(N*singular(N)))
            writer.writerow([N]+list(result))
            fp.flush()
            print(N,*(round(x,5) for x in result),flush=True)
