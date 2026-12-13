"""Run with OMP_NUM_THREADS=1 and python -B. No external data or cache."""
import os
os.environ['OMP_NUM_THREADS']='1'
import math, csv
import numpy as np
from numba import njit
from scipy.integrate import cumulative_trapezoid

def root_floor(n,k):
    r=int(n**(1/k))
    while r**k>n: r-=1
    while (r+1)**k<=n: r+=1
    return r

def primes_up_to(n):
    a=np.ones(n+1,dtype=bool)
    a[:2]=False
    for i in range(2,math.isqrt(n)+1):
        if a[i]: a[i*i::i]=False
    return np.where(a)[0]

def buchstab(h):
    x=np.arange(10*h+1)/h
    w=np.zeros_like(x)
    w[h:2*h+1]=1/x[h:2*h+1]
    for j in range(2,10):
        i=j*h
        w[i:i+h+1]=(j*w[i]+cumulative_trapezoid(w[i-h:i+1],dx=1/h,initial=0))/x[i:i+h+1]
    return x,w

@njit
def block(lo,n,ps,z):
    # lo is odd and exceeds sqrt(N)
    rem=np.arange(lo,lo+2*n,2,dtype=np.int32)
    sp=np.full(n,1000000000,dtype=np.int32)
    la=np.ones(n,dtype=np.int8)
    mu=np.ones(n,dtype=np.int8)
    for p in ps[1:]:
        j=(-lo*((p+1)//2))%p
        for i in range(j,n,p):
            if sp[i]>p: sp[i]=p
            if p<z or sp[i]<z: continue
            v=rem[i]//p
            la[i]=-la[i]
            if v%p==0:
                mu[i]=0
                while v%p==0:
                    la[i]=-la[i]
                    v//=p
            rem[i]=v
    for i in range(n):
        if rem[i]>1: la[i]=-la[i]
        mu[i]*=la[i]
    return sp,la,mu

@njit
def count(N,lo,end,ps,z,k,h,seed):
    np.random.seed(seed)
    out=np.zeros(22,dtype=np.int64)
    bins=np.zeros((40,40),dtype=np.int64)
    freq=np.zeros(ps[-1]+1,dtype=np.int64)
    loc=np.zeros(len(freq),dtype=np.int32)
    for pp in ps:
        loc[pp]=min(39,max(0,int(100*math.log(pp)/math.log(N))-10))
    while lo<end:
        n=min(262144,(end-lo+1)//2)
        s,l,u=block(lo,n,ps,z)
        t,b,v=block(N-lo-2*n+2,n,ps,z)
        for i in range(n):
            j=n-1-i
            p,q=s[i],t[j]
            if p>=z and p<1000000000 and N%p!=0: freq[p]+=1
            if q>=z and q<1000000000 and N%q!=0 and lo+2*i!=N//2: freq[q]+=1
            if min(p,q)<z: continue
            mult=1 if lo+2*i==N//2 else 2
            m=int(p==1000000000)
            r=int(q==1000000000)
            g=m*r
            a=0
            c=0
            if m: a=2*np.random.randint(2)
            if r: c=a if mult==1 else 2*np.random.randint(2)
            d,e=a,c
            if g:
                d,e=(a,2-a) if mult==2 else (0,0)
            out[0]+=mult
            out[1]+=mult*(m+r)
            out[2]+=mult*g
            out[3]+=mult*(a+c)
            out[4]+=mult*(a*c)
            out[5]+=mult*(d+e)
            ref=1-l[i]*b[j]
            out[6]+=mult*ref
            out[7]+=mult*ref*(m+r)
            out[8]+=mult*(2+l[i]+b[j])
            out[9]+=mult*((1+l[i])*(m+r)+(1+b[j])*(m+r))
            if mult==2:
                out[10]+=r
                if p>h:
                    out[11]+=1+v[j]*(q>h)
                    out[12]+=r*(1+v[j]*(q>h))
            if m or r: continue
            if min(p,q)>=k:
                out[13]+=mult
            elif p==q or N%p==0 or N%q==0:
                out[14]+=mult
            else:
                bins[loc[p],loc[q]]+=1
                bins[loc[q],loc[p]]+=mult-1
                out[15]+=mult
                out[16]+=mult*ref
                out[17]+=mult*(2+l[i]+b[j])
                if mult==2 and p>h: out[18]+=1+v[j]*(q>h)
                if (max(p,q)**3>=N): out[19]+=mult
                if max(p,q)**3>=N: out[20]+=mult*ref
                if max(p,q)**3>=N: out[21]+=mult*(2+l[i]+b[j])
        lo+=2*n
    return out,bins,freq

def evaluate(N,xx,w):
    L=math.log(N)
    z=root_floor(N-1,10)+1
    k=root_floor(N**9-1,25)+1
    h=int(math.exp(math.sqrt(L)))
    lo=(root_floor(N**7,8)+1)|1
    ps=primes_up_to(math.isqrt(N))
    S=2*0.6601618158468695739
    n=N
    for p in ps:
        if n%p==0:
            if p>2: S*=(p-1)/(p-2)
            while n%p==0: n//=int(p)
    if n>2: S*=(n-1)/(n-2)
    B=S*N/L**2
    def bench(p):
        t=np.log(p)/L
        return np.interp(1/t-1,xx,w)/t/p
    good=ps[(ps>=z)&(N%ps!=0)]
    def total(p):
        y=bench(p)
        return y.sum()**2-y@y
    K=total(good)-total(good[good>=k])
    core=total(good[good<=root_floor(N-1,3)])
    V=np.prod(1-1/ps[ps<=h])
    seed=N+73
    o,bins,freq=count(N,lo,N//2+1,ps,z,k,h,seed)
    assert o[0]-o[1]+o[2]==sum(o[13:16]) and o[12]==0
    T,M,G,A,F,U,Tr,Mr,Tl,Ml,Pr,Ha,Hg,H,E,D,Dr,Dl,Dh,J,Jr,Jl=o/B
    # folded one-sided HA2 experiment ignores the midpoint, absent on all test rows
    assert N//2%2==0 or N//2%3==0 or N//2%5==0
    assert bins.sum()==o[15]
    f=freq[good]*L/N
    g=f[good>=k]
    Kprod=f.sum()**2-f@f-g.sum()**2+g@g
    if N==10**9: table(good,bench(good),bins,B,xx,w)
    result=dict(N=N,Kprod=Kprod,Xprod=D-Kprod,zceil=z,k=k,h=h,B=B,K=K,T=T,M=M/2,G=G,H=H,E=E,D=D,X=D-K,
        U_M=U/2,U_G=0,U_Xeq=T-U-H-E-K,
        ind_M=A/2,ind_G=F,ind_Xeq=T-A+F-H-E-K,
        ref_M=Mr/2,ref_T=Tr,ref_X=Dr-K,
        plus_M=Ml/4,plus_T=Tl/2,plus_X=Dl/2-K,
        ha_left=2*Ha/(V*L),ha_right=2*Pr,ha_G=2*Hg/(V*L),
        ha_Xeq=T-2*Ha/(V*L)-2*Pr-H-E-K,
        strip=J,strip_K=K-core,strip_ref=Jr,strip_plus=Jl/2,
        cost=K+H+E+M-T-G)
    print({i:round(float(y),5) for i,y in result.items()},flush=True)
    return result

def table(good,base,bins,B,xx,w):
    from scipy.integrate import quad
    rho=np.ones_like(w)
    h=len(w)//10
    for j in range(1,10):
        i=j*h
        rho[i:i+h+1]=rho[i]-cumulative_trapezoid(rho[i-h:i+1]/xx[i:i+h+1],dx=1/h,initial=0)
    def mass(i):
        a=(10+i)/100
        b=(11+i)/100
        raw=quad(lambda t:np.interp(1/t-1,xx,w)/t**2,a,b)[0]
        sign=quad(lambda t:np.interp(1/t-2,xx,rho)/t/(1-t),a,b)[0]
        return raw,sign
    vals=[mass(i) for i in range(40)]
    order=(100*np.log(good)/math.log(10**9)).astype(int)-10
    sums=np.bincount(order,weights=base,minlength=40)
    sq=np.bincount(order,weights=base**2,minlength=40)
    with open('cells.csv','w',newline='',encoding='utf8') as fp:
        wr=csv.writer(fp)
        wr.writerow(['t_start','s_start','main_limit','anti_limit','anti_gap','D_1e9','K_1e9','X_1e9'])
        for i,(a,u) in enumerate(vals):
            for j,(b,v) in enumerate(vals):
                if min(i,j)>=26: continue
                comp=sums[i]*sums[j]-(i==j)*sq[i]
                wr.writerow([(10+i)/100,(10+j)/100,a*b,a*b-u*v,-u*v,bins[i,j]/B,comp,bins[i,j]/B-comp])

if __name__=='__main__':
    xx,w=buchstab(100000)
    print('10 omega(10)',10*w[-1])
    with open('samples.csv','w',newline='',encoding='utf8') as f:
        for idx,N in enumerate([2**20,2**22,2**24,10**8,7**10-1,7**10+1,10**9,2**30]):
            row=evaluate(N,xx,w)
            if idx==0:
                writer=csv.DictWriter(f,fieldnames=list(row))
                writer.writeheader()
            writer.writerow(row)
            f.flush()

