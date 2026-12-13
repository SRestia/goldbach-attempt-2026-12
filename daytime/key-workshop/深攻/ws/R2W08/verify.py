"""Run via python -B verify.py from R2W08. Reuse W08 integer bounds with -B."""
from scan import *
import sys
from pathlib import Path
sys.path.append(str(Path('../../../钥匙工坊/ws/W08').resolve()))
import probe
from fractions import Fraction as F
@njit
def capacity(n,ps,fs):
    # a[t],b[t] are largest and second largest eligible small primes
    a=np.zeros(n//2,np.int16)
    b=np.zeros_like(a)
    c=np.zeros(n//2,np.int8)
    for p in ps:
        for i in range(p//2,n//2,p):
            b[i]=a[i]
            a[i]=p
            c[i]+=1
    for p in fs:
        for i in range(p//2,n//2,p):c[i]=-1
    count=0
    for i in range(1,n//4):
        j=n//2-1-i
        if c[i]>=3 and c[j]>=3 and np.int64(a[i])*b[i]*a[j]*b[j]>n:
            count+=2
    return count
def cert(h,p,tables):
    # Replicate probe.certify tail for nonnegative tables. Signed ones use absolute mass.
    p=list(map(int,p)); r=probe.R; rho=probe.rho; S=probe.S
    m=list(map(sum,h)); N=sum(m)
    def prod(x):
        a=F(1)
        for q in p:a*=1+x/q
        return a
    def val(k):
        return sum(abs(c)*(1+rho)**(i+j) for i,row in enumerate(k) for j,c in enumerate(row))/N
    tail=max(map(val,tables.values()))/prod(-2*rho)+(sum(c*(1+rho)**i for i,c in enumerate(m))/N/prod(-rho))**2
    D=0
    while tail>F(1,10**6):
        D+=1
        tail*=r/rho
    lo,hi=probe.invbounds(p,D)
    def cell(j,k,ent):
        low=high=0
        for a,b,c in ent:
            if a>j or b>k: continue
            d=j+k-a-b
            w=c*comb(d,j-a)
            if (a+b)%2:w=-w
            low+=w*(lo[d] if w>=0 else hi[d])
            high+=w*(hi[d] if w>=0 else lo[d])
        return low,high
    f=[cell(j,0,probe.moments(h)) for j in range(D)]
    scales=[r**i/(N*S)**2 for i in range(D)]
    print('N',N,'g',float(F(m[0],N)/prod(F(-1))),'D',D,flush=True)
    for name,k in tables.items():
        assert list(map(sum,k))==m and k==list(map(list,zip(*k)))
        ent=probe.moments(k)
        top=[(F(0),None)]*3
        upper=[tail,tail,F(0)]
        second=[F(0)]*3
        for d in range(2,D):
            for i in range(1,d//2+1):
                j=d-i
                a,b=cell(i,j,ent)
                v=[x*y for x in f[i] for y in f[j]]
                low=a*N*S-max(v); high=b*N*S-min(v)
                lb=max(low,-high,0)*scales[d]
                ub=max(-low,high)*scales[d]
                for l in ([0] if i==1 else ([0,1,2] if (i,j)==(2,7) else [0,1])):
                    if lb>top[l][0]:
                        second[l]=upper[l]
                        top[l]=(lb,(i,j))
                    else:second[l]=max(second[l],ub)
                    upper[l]=max(upper[l],ub)
        assert all(0<=upper[l]-top[l][0]<F(1,10**12) and second[l]<top[l][0] for l in range(3))
        print(name,'G',k[0][0],'min',min(map(min,k)),*((round(float(x),11),ij) for x,ij in top),flush=True)
def tests():
    ns=[18314,16384,33038,510510,3573570,5615610,10**6,10**7,16777148,16777162,10**8,131092,2097176,1048598,1048574,6235886,1021028]
    for n,h,p,fs in stream(ns):
        print('n',n,fs,flush=True)
        h=h[:9,:9]; H=h.tolist()
        assert (h.sum()==nprod(n,fs)-2)
        tables={'real':H}
        if n in (18314,10**6,10**7,16777162,10**8):
            tables.update(U=probe.control(H,n,True),half=probe.control(H,n,False))
            for t in (0,1):
                b=np.zeros(len(h),np.int64)
                b[t:t+3]=[1,-2,1]
                z=np.outer(b,b)
                if t==0:
                    M=h[0,0]
                else:
                    count=capacity(n,p,np.array(fs[1:],np.int64))
                    M=min(count,int((h[z>0]//z[z>0]).min())//2*2)
                    print('ordered eligible',count,'removed subcubes',M,flush=True)
                K=h-M*z
                assert np.all(K@np.arange(len(h))==h@np.arange(len(h)))
                if K.min()<0: print('invalid deleted');continue
                tables['erase' if t==0 else 'roots']=K.tolist()
        cert(H,p,tables)
if __name__=='__main__':
    tests()
