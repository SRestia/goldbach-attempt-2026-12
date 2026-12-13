"""Odd-only, exact divisor enumeration for LA_S1. No compiled cache."""
import math, sys, time
import numpy as np
from numba import njit

@njit
def sieve(n):
    s=np.zeros(n//2,np.uint16)
    s[0]=1
    for p in range(3,int(math.sqrt(n))+1,2):
        if s[p//2]==0:
            for i in range(p*p//2,n//2,p):
                if not s[i]: s[i]=p
    return s

@njit
def coin(x,seed):
    y=np.uint64(x)+np.uint64(seed)*np.uint64(0x9e3779b97f4a7c15)
    y=(y^(y>>np.uint64(30)))*np.uint64(0xbf58476d1ce4e5b9)
    y=(y^(y>>np.uint64(27)))*np.uint64(0x94d049bb133111eb)
    return 1 if (y^(y>>np.uint64(31)))&np.uint64(1) else -1

@njit
def color(p,n,s):
    if 2*p==n: return -1
    if 2*p>n and s[(n-p)//2]==0: return -coin(n-p,101)
    return coin(p,101)

@njit
def mob(x,s):
    t=1
    while x>1:
        p=int(s[x//2])
        if not p: return -t
        x//=p
        if x%p==0:return 0
        t=-t
    return t

@njit
def shape(x,h):
    a=.5-x
    t=a/h-1.
    if t<=.001: return 0.
    if t>=.999: return a
    return a/(1+math.exp(1/t-1/(1-t)))

@njit
def hval(r,f,k,h):
    lr=math.log(r)
    v=.5
    for mask in range(1,1<<k):
        d=1
        sign=1
        for j in range(k):
            if mask & (1<<j):
                d*=f[j]
                sign=-sign
        if d*d<=r: v+=sign*shape(math.log(d)/lr,h)
    return v

@njit
def rough(x,s,y):
    p=s[x//2]
    return (x>y and (not p or p>y))

@njit
def ha(x,n,s,y,norm):
    if not rough(x,s,y):return 0.
    return norm*(1+mob(n-x,s)) if rough(n-x,s,y) else norm

@njit
def run(n,s,y,z,norm,h,u):
    out=np.zeros(32)
    blk=np.zeros((32,4))
    f=np.zeros(16,np.int64)
    div=np.zeros(4096,np.int64)
    div[0]=1
    for m in range(3,n//2,2):
        r=n-m
        if not rough(r,s,z):continue
        k=0
        t=r
        mu=ch=1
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
            ch*=color(p,n,s)
        if not mu:continue
        H=hval(r,f,k,h)
        F=mu*H
        G=(1. if k==1 else 0.)-(1-mu)*H
        nu=1-(1+ch)*(1-mu)
        lm=math.log(m)
        prime=(s[m//2]==0)
        w=lm if prime else 0.
        cw=(1+color(m,n,s))*w if prime else 0.
        hw=ha(m,n,s,y,norm)
        lam=0.
        wU=0.
        bU=0.
        bT=0.
        bHA=0.
        bL=0.
        nd=1
        t=m
        while t>1:
            p=int(s[t//2])
            if not p:p=t
            pp=1
            lp=math.log(p)
            prev=nd
            e=0
            while t%p==0:
                t//=p
                pp*=p
                e+=1
                for j in range(prev):
                    d=div[j]*pp
                    div[nd]=d
                    nd+=1
                    if d!=m:bHA-=ha(d,n,s,y,norm)
                a=m//pp
                if a==1:
                    lam=lp
                    wU=lp*(1+color(p,n,s)) if e==1 else lp
                else:
                    bT-=lp
                    bU-=lp*(1+color(p,n,s)) if e==1 else lp
                    if e%2==0:bL-=2*lp
                    j=int(math.log2(a))
                    blk[j,0]-=lp*F
                    blk[j,1]+=lp*abs(F)
                    if pp>u and a>u:
                        c=-1
                        for d in (3,5,7,11,13):
                            if a%d==0:c+=1
                        if a%15==0:c-=1
                        blk[j,2]+=c*lp*F
                        blk[j,3]+=abs(c)*lp*abs(F)
        T=bT*F
        out[0]+=T
        out[1]+=abs(T)
        out[2]+=coin(r,20261212)*bT*H
        out[3]+=T*T
        out[4]+=bU*nu*H
        out[5]+=bT*H
        out[6]+=bHA*F
        out[7]+=bU*F
        out[8]+=bL*F
        out[9]+=lm*F
        out[10]+=lam*F
        out[11]+=w*F
        out[12]+=w*H
        out[13]+=w*G
        out[14]+=w*(k==1)
        out[15]+=cw*nu*H
        out[16]+=w*H
        out[17]+=hw*F
        out[18]+=(wU-lm)*nu*H
        out[19]+=(hw-lm)*F
        out[20]+=w*abs(G)
        out[21]+=w*abs(H)
        out[22]+=cw*(1+ch)*(k==1)
        out[23]+=cw*H
        out[24]+=cw*(1+ch)*G
        out[25]+=(lam-lm)*F
        out[26]+=hw*H
        out[27]+=hw*G
        out[28]+=hw*(k==1)
        out[29]+=w*H*(k==2)
        out[30]+=1
        out[31]+=w*H*(k>1)
    return out,blk

def params(n):
    L=math.log(n)
    z=math.exp(.35*L**.8)
    y=math.exp(math.sqrt(L))
    norm=1.
    S=1.320323631693739
    for p in range(2,int(max(y,math.sqrt(n)))+1):
        if any(p%d==0 for d in range(2,math.isqrt(p)+1)):continue
        if p<=y:norm*=p/(p-1)
    t=n
    for p in range(2,math.isqrt(n)+1):
        if t%p:continue
        if p>2:S*=(p-1)/(p-2)
        while t%p==0:t//=p
    if t>2:S*=(t-1)/(t-2)
    return y,z,norm,n*S/(2*L)

names='T absT random sigma Uslot Lright HAslot Uleft Lleft I Lambda B O C P Usource Lsource HAsource Urem HArem E absH UP UO UC Tcheck HAO HAC HAP semi count comp'.split()
if __name__=='__main__':
    ns=list(map(int,sys.argv[1:]))
    start=time.time()
    s=sieve(max(ns))
    print('N y z M '+' '.join(names)+' force16 abs16 seconds',flush=True)
    for n in ns:
        y,z,norm,M=params(n)
        assert y>z>2 and z*z>1
        v,blk=run(n,s,y,z,norm,1/32,16)
        v[3]=math.sqrt(v[3])
        v/=M
        v[30]=round(v[30]*M)
        blk/=M
        assert max(abs(v[0]-v[25]),abs(v[0]-blk[:,0].sum()),abs(v[12]+v[13]-v[14]-v[11]),abs(v[23]+v[24]-v[22]-v[15]),abs(v[26]+v[27]-v[28]-v[17]),abs(v[22]),abs(v[28]))<2e-7
        print(n,*('%.11g'%a for a in [y,z,M,*v,*blk.sum(axis=0)[2:],time.time()-start]),flush=True)
        if n==max(ns):
            print('dyadic T absT force16 abs16')
            for j,row in enumerate(blk):
                if row[1]:print(j,*('%.10g'%a for a in row))
