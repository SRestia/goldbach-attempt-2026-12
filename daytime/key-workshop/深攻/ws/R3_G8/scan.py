"""Run with OMP_NUM_THREADS=1 and python -B. Only odd unit representatives, N<=10**8."""
import os
os.environ["OMP_NUM_THREADS"]="1"
os.environ["OPENBLAS_NUM_THREADS"]="1"
import math, csv, time
from numba import njit
import numpy as np

@njit
def odd_sieve(n):
    tab=np.zeros(n//2+1,np.uint16)
    for p in range(3,int(math.sqrt(n))+1,2):
        if tab[p//2]==0:
            for i in range(p*p//2,len(tab),p):
                if tab[i]==0: tab[i]=p
    return tab

@njit
def factors(n,s):
    res=1.3203236316937391479
    while n%2==0: n//=2
    while n>1:
        p=int(s[n//2]) or n
        res*=(p-1)/(p-2)
        while n%p==0:n//=p
    return res

@njit
def weights(n,s,h,k):
    x=1/h
    y=1/k
    lam=1
    omega=0
    while n>1:
        p=int(s[n//2]) or n
        t=math.log(p)
        x*=-math.expm1(-t*h)
        y*=-math.expm1(-t*k)
        omega+=1
        while n%p==0:
            n//=p
            lam=-lam
    return x,y,lam,omega

@njit
def measure(n,s,control):
    L=math.log(n)
    h=.25/L
    k=.79/L
    z=math.exp(.35*L**.8)
    tot=np.zeros((7,2,2))
    pp=np.zeros(2)
    cc=np.zeros(2)
    size=0
    rep=0
    mass=0.
    c=np.ones(7)
    e=np.ones(7)
    np.random.seed(n+833)
    for m in range(1,n//2,2):
        if math.gcd(m,n)!=1:continue
        size+=2
        r=n-m
        x,y,l,o=weights(m,s,h,k)
        t,v,j,w=weights(r,s,h,k)
        p=m>1 and s[m//2]==0
        q=s[r//2]==0
        if p and q:
            rep+=2
            mass+=2*math.log(m)*math.log(r)
            pp[0]+=2*x*t
            pp[1]+=2*y*v
        if o>=2 and w>=2:
            cc[0]+=2*x*t
            cc[1]+=2*y*v
        if control:
            c[1]=2*np.random.randint(2) if p else 1.
            e[1]=(2-c[1] if p else 2*np.random.randint(2)) if q else 1.
            c[2]=2*np.random.randint(2) if p else 1.
            e[2]=2*np.random.randint(2) if q else 1.
            c[3]=1+l
            e[3]=1+j
            c[4]=e[4]=1-l*j
            rough=(m>1 and (p or s[m//2]>z) and (q or s[r//2]>z))
            c[5]=e[5]=2*np.random.randint(2) if rough and not(p and q) else 1.
            c[6]=e[6]=4*(np.random.randint(4)==0) if o>=2 and w>=2 and rough else 1.
        for i in range(7 if control else 1):
            a=c[i]*x
            b=e[i]*t
            tot[i,0,0]+=2*a*b
            tot[i,0,1]+=2*(a-1)*(b-1)
            a=c[i]*y
            b=e[i]*v
            tot[i,1,0]+=2*a*b
            tot[i,1,1]+=2*(a-1)*(b-1)
    S=factors(n,s)
    den=S*n
    return S,size,rep,mass/den,pp/den,cc/den,tot/den

def main():
    start=time.time()
    special={2**k for k in range(10,27)}
    special.update(x*t for x in (210,2310,30030,510510,9699690)
                   for t in (1,2,3,5,7,11,17,31,101,1009,10007) if 100<=x*t<=10**8)
    special.update([10**j for j in range(2,9)])
    s=odd_sieve(max(special))
    models=['true','U','iid','Liouville','reflection','edge','CC']
    fields='N model S units reps R PP25 PP79 CC25 CC79 Q25 D25 Q79 D79'.split()
    with open('scan.csv','w',newline='') as f:
        out=csv.writer(f)
        out.writerow(fields)
        for n in sorted(set(range(100,32769,2))|special):
            S,size,rep,R,pp,cc,A=measure(n,s,n in special)
            for name,ar in zip(models,A if n in special else A[:1]):
                out.writerow([n,name,S,size,rep,R,*pp,*cc,*ar.ravel()])
            if n in special:
                f.flush()
                print(n,round(time.time()-start,2),A[0,:,1],flush=True)

if __name__=='__main__':main()

