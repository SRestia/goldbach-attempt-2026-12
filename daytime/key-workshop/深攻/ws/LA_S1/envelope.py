"""Lower sums on the simplex. One cell representative per permutation orbit.
Every ordinary cell contribution is rounded down to units of 1/10^12.
"""
import math,sys
from numba import njit
import numpy as np

@njit
def part(k,N,m):
    a=np.ones(k,np.int64)
    fac=np.array([1,1,2,6,24,120,720])
    euler=np.array([0,1,4,1,0,0]) if k==4 else np.array([0,1,26,66,26,1])
    total=0
    count=0
    i=0
    left=N-m
    while i>=0:
        if a[i]*(k-i)>left or a[i]>=N//2:
            i-=1
            if i>=0:
                left+=a[i]
                a[i]+=1
            continue
        if i<k-2:
            left-=a[i]
            i+=1
            a[i]=a[i-1]
            continue
        a[k-1]=left-a[k-2]
        if a[k-1]<N//2:
            # Singletons below half. For k=4, pairs are the only remaining
            # terms. For k=6 there are pairs, triples, and complementary pairs.
            # All terms measured in units 1/(k*N).
            val=k*((k-3)*N//2)
            lo=max(0,m-(k-2))
            hi=min(2,m)
            for u in range(k):
                for v in range(u+1,k):
                    w=N//2-a[u]-a[v]
                    if k==4:
                        # secant for (w-t)+
                        if w>=hi:val-=k*w-2*m
                        elif w>lo:val-=(w-lo)*(k*hi-2*m)//(hi-lo)
                    else:
                        # secant for |w-t|
                        val-=(abs(w-lo)*(k*hi-2*m)+abs(w-hi)*(2*m-k*lo))//(hi-lo)
            if k==6:
                for u in range(1,6):
                    for v in range(u+1,6):
                        val+=abs(k*(N//2-a[0]-a[u]-a[v])-3*m)
            if val>0:
                count+=1
                # max product: fill lowest equal groups up to +1.
                d=1
                rep=1
                j=0
                while j<k:
                    b=j+1
                    while b<k and a[b]==a[j]:b+=1
                    rep*=fac[b-j]
                    length=b-j
                    numer=a[j]*length+max(0,min(m,b)-j)
                    denom=length**length
                    d*=(numer**length+denom-1)//denom
                    j=b
                total+=(val*1000000000000*euler[m])//(k*fac[k-1]*rep*d)
        a[i]+=1
    return total,count

if __name__=='__main__':
    for k,n in [(4,int(sys.argv[1])),(6,int(sys.argv[2]))]:
        assert 0<n<=(800 if k==4 else 200) and n%2==0
        t=0
        for m in range(1,k):
            r,c=part(k,n,m)
            print(k,n,m,r,c,flush=True)
            t+=r
        print('sum',k,t,t/1e12,flush=True)
