"""Ji-Lab GA2P. D:/anaconda/python.exe -B ga2p.py. Single process, no JIT cache."""
import os
for var in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMBA_NUM_THREADS"):
    os.environ[var]="1"
import math, csv
import numpy as np
from numba import njit

def ceilroot(n,k):
    a=round(n**(1/k))
    while a**k<n: a+=1
    while (a-1)**k>=n: a-=1
    return a

def params(n):
    return (ceilroot(n**7+1,8),ceilroot(n,8),ceilroot(n,6),ceilroot(n,3),
            int(math.exp(math.sqrt(math.log(n)))),ceilroot(n,14))

def smallprimes(n):
    a=np.ones(n+1,bool); a[:2]=0
    for p in range(2,math.isqrt(n)+1):
        if a[p]: a[p*p::p]=0
    return np.flatnonzero(a)

def scale(n,pr):
    # Numerical singular product cut at 10^6; remaining factors of n included.
    q=pr[1:].astype(float)
    s=2*np.prod(1-1/(q-1)**2)
    d=n
    for p in pr.tolist():
        if p*p>d: break
        if d%p==0:
            if p>2: s*=(p-1)/(p-2)
            while d%p==0: d//=p
    if d>2: s*=(d-1)/(d-2)
    return s*n/math.log(n)**2

@njit
def sieve(n):
    sp=np.zeros(n//2,np.uint16)
    sp[0]=1
    for p in range(3,int(math.sqrt(n))+1,2):
        if not sp[p//2]:
            for i in range(p*p//2,n//2,p):
                if not sp[i]: sp[i]=p
    return sp

@njit
def bit(x,seed):
    y=np.uint64(x)+np.uint64(seed)*np.uint64(0x9e3779b97f4a7c15)
    y=(y^(y>>np.uint64(30)))*np.uint64(0xbf58476d1ce4e5b9)
    y=(y^(y>>np.uint64(27)))*np.uint64(0x94d049bb133111eb)
    return int((y^(y>>np.uint64(31)))&np.uint64(1))

@njit
def kind(x,sp,z,v,y,u):
    p=int(sp[x//2])
    if p==0: return 64+8,1,-1
    if p<z: return 1,0,0   # R14 minus R8
    f=int(p>=v)
    h=int(p>u)
    k=0; o=0; mu=1
    while p>0:
        o+=1
        k+=int(p<y)
        x//=p
        if x%p==0: mu=0
        p=int(sp[x//2])
    o+=1
    k+=int(x<y)
    if o%2: mu=-mu
    return f*64+o*8+k,h,mu

@njit
def signed_total(n,sp,lo,z,v,y,u,z14):
    total=0
    for x in range(lo|1,n-lo+1,2):
        p=int(sp[x//2])
        if p and p<z: continue
        i,_,_=kind(x,sp,z,v,y,u)
        total+=(2-i%8)*(1-2*((i//8)%2))
    return total

@njit
def tables(n,sp,lo,z,v,y,u,z14):
    assert z<=u and lo>u and z14>2
    c=np.zeros((5,128,128),np.int64)
    ha=np.zeros((2,128,128),np.int64)
    for m in range(lo|1,n-lo+1,2):
        a=int(sp[m//2])
        if a and a<z14: continue
        r=n-m
        b=int(sp[r//2])
        if b and b<z14: continue
        i,h,_=kind(m,sp,z,v,y,u)
        j,l,mu=kind(r,sp,z,v,y,u)
        c[0,i,j]+=1
        for slot in (1,2):
            e=1; d=1
            if i==72:
                e=2*int(bit(m,101+slot))
                if slot==1 and j==72:
                    if m==r: e=0
                    elif m>r: e=2-2*int(bit(r,102))
            if j==72:
                d=2*int(bit(r,101+slot))
                if slot==1 and i==72:
                    if m==r: d=0
                    elif r>m: d=2-2*int(bit(m,102))
            c[slot*2-1,i,j]+=e
            c[slot*2,i,j]+=e*d
        ha[0,i,j]+=h*(1+l*mu)
        if r>n//2: ha[1,i,j]+=h*(1+l*mu)
    return c,ha

def calc(n,sp,pr):
    pars=params(n)
    c,ha=tables(n,sp,*pars)
    w,un,uu,ind,ii=c
    assert np.array_equal(w,w.T)
    B=scale(n,pr)
    norm=1/(math.log(n)*np.prod(1-1/pr[pr<=pars[-2]].astype(float)))
    def vectors(i):
        k=i%8; o=i//8%8; R=(i>=64)*1; P=(i==72)*1
        return P,R,(o==3)*(k==1)*1,1-2*(o%2),(2-k)*(i>1),o,k
    a,b=np.ogrid[:128,:128]
    p,f,j,s,_,o,k=vectors(a)
    q,g,l,t,W,r,d=vectors(b)
    def sm(a): return int(a.sum())
    A=sm(w*p*W); X=sm(w*p*t*W); G=sm(w*p*q); T=sm(w*p*l)
    D=sm(w*f*l); Y=sm(w*f*s*l)
    E1=sm(w*p*(t<0)*np.maximum(-W,0))
    E2=sm(w*(f-p)*(s<0)*l)
    assert E1==2*G+T-(A-X)//2 and (A-X)%2==0
    assert 2*E2==D-Y-2*T
    assert X-Y==A-D-4*G+2*(E1+E2)
    assert X-Y==-A+D+2*sm(w*p*(t>0)*W)-2*sm(w*f*(s>0)*l)
    row=dict(N=n,B=B,A2=A,X2raw=X,D=D,Y=Y,G=G,T=T,E1=E1,E2=E2,Z=(X-Y)/(2*B))
    H2=sm(w*t*W)
    K2=sm(w*(1-p)*t*W)+Y
    assert H2-K2==X-Y
    sigma2=signed_total(n,sp,*pars)
    H0=sigma2/2*math.prod(1-1/(p-1) for p in pr[pr<pars[-1]].tolist() if n%p)
    row.update(H2=H2,K2=K2,Hnorm=H2/(2*B),Knorm=K2/(2*B),sigma2=sigma2,
               H0=H0,err=(H2/2-H0)/B,center=(K2/2-H0)/B)
    for name,m,h in [('U',un,uu),('half',ind,ii)]:
        # prime signs at the reflected endpoint are 1-2*P_model
        An=sm(m*p*W); Gn=sm(h*p*q)
        Xn=sm(m*p*(t+2*q)*W)-4*Gn
        Yn=sm(w*f*(s+2*p)*l)-2*sm(m*p*l)
        assert Xn-Yn==An-D-4*Gn+2*(sm(m*p*(t<0)*np.maximum(-W,0))+E2)
        row.update({name:(Xn-Yn)/(2*B),name+'G':Gn,name+'A2':An,name+'X2':Xn,name+'Y':Yn})
    assert row['UG']==0
    for name,edge in [('plus',1+t),('reflect',1-s*t)]:
        Ax=sm(w*p*W*edge); Xx=sm(w*p*t*W*edge)
        Dx=sm(w*f*l*edge); Yx=sm(w*f*s*l*edge)
        assert Ax==Xx
        row.update({name:(Xx-Yx)/(2*B),name+'A2':Ax,name+'D':Dx,name+'Y':Yx})
    for ix,name in enumerate(('HA','HAupper')):
        win=1+ix
        Ah=sm(ha[ix]*W)*norm
        Xh=sm(ha[ix]*t*W)*norm
        assert sm(ha[ix]*q)==0
        row.update({name:(win*Xh-Y)/(2*B),name+'A2':win*Ah,name+'X2':win*Xh,
                    name+'T':win*sm(ha[ix]*l)*norm})
    # Permute only opposite R14. Keep R6 sites opposite P frozen.
    emax=sm(w*f*q*(s<0)*np.maximum(k-2,0))
    for kk in range(3,8):
        mask=(a>1)*(f==0)*(k==kk)
        emax+=(kk-2)*min(sm(w*mask*(s<0)),sm(w*mask*q))
    # R6 non-J composites opposite C14, all k movable.
    pool=(f-p)*(1-j)*(1-q)
    force=sm(w*f*j*l)
    codd=sm(w*pool*(s<0))
    slots=sm(w*pool*l)
    mx=force+min(codd,slots)
    assert emax>=E1 and mx>=E2
    # Smaller subgroup: fix ALL sites except k=0,2 non-J R6 composites away from P
    sub=pool*((k==0)|(k==2))
    delta=min(sm(w*sub*l*(s>0)),sm(w*sub*(l==0)*(s<0)))
    row.update(E1max=emax,E2max=mx,force=force,codd=codd,slots=slots,swap=delta,
               donors=sm(w*pool*(o==3)*(k==2)),evenJ=sm(w*f*l*(s>0)),
               Zswap=(X-Y+2*delta)/(2*B),Zmax=(X-Y+2*(emax+mx-E1-E2))/(2*B),
               ZfixP=(X-Y+2*(mx-E2))/(2*B))
    return row

if __name__=='__main__':
    ns=[10**6,10**7,2**26,10**8,2**29,999999998,10**9,2**30]
    pr=smallprimes(10**6)
    sp=sieve(max(ns))
    with open('counts.csv','w',newline='',encoding='utf-8') as file:
        for n in ns:
            row=calc(n,sp,pr)
            if n==2**26:
                assert [row[x] for x in ['A2','X2raw','D','Y','G','T']]==[1010317,-10337,155488,-652,237046,53450]
            if n==ns[0]:
                wr=csv.DictWriter(file,fieldnames=list(row)); wr.writeheader()
            wr.writerow(row); file.flush()
            print(n,*(round(row[x],6) for x in ('Z','err','center','Zswap','ZfixP','Zmax')),flush=True)
