import scan as s
from scan import math, np, njit
@njit
def mark(low,high,pr):
    # odd indices [low,high)
    a=np.zeros(high-low,np.uint16)
    for p in pr[::-1]:
        if p*p>=2*high:continue
        start=max(p*p//2,low+(p//2-low)%p)
        for j in range(start,high,p):a[j-low]=p
    return a
@njit
def segmented(n,lo,pr):
    R=P=PP=RR=PR=HH=HK=KK=E=D=0
    half=n//2
    stop=(half+1)//2
    step=1<<19
    z=n**.1
    h=n**.36
    for i in range(lo,stop,step):
        j=min(stop,i+step)
        a=mark(i,j,pr)
        b=mark(half-j,half-i,pr)
        for u in range(j-i):
            p=int(a[u])
            q=int(b[j-i-1-u])
            w=1 if 2*(i+u)+1==half else 2
            if (p and p<z) or (q and q<z): continue
            RR+=w
            if not p or not q:
                PR+=w*((p==0)+(q==0))
                PP+=w*(p==0 and q==0)
                continue
            if p>=h and q>=h:
                HH+=w
                continue
            if n%p==0 or n%q==0:
                E+=w
                continue
            D+=w
            if p**3>n and q**3>n:
                if max(p,q)>=h:HK+=w
                else:KK+=w
    return D,E,PP,RR,PR//2,HH,HK,KK
def check(n,w):
    n=int(n)
    pr=s.sieve(2*math.isqrt(n)+10)[0]
    pr=2*np.flatnonzero(pr==0)[1:]+1
    d,e,g,r,m,h,j,k=segmented(n,(s.boundary(n)+1)//2,pr)
    B=n*s.singular(n,pr)/math.log(n)**2
    K=s.cost(n,pr,w)
    assert d+e+h==g+r-2*m
    print(n,d,e,g,r,m,h,j,k,round(B,5),round(K,8),round(d/B-K,9),round((d+e)/B-K,6),flush=True)
if __name__=='__main__':
    w=s.buch(200000)
    cnt=np.zeros(5**10//2+1,np.int8)
    for p in [11,13,17,19,23,29,31,37,41,43,47,53,59,61]:
        cnt[::p]+=1
    ns=2*np.flatnonzero(cnt>=3)
    n=s.blocks(ns[ns>=2**21],w)
    s.direct(int(n),*s.sieve(int(n)),w,True)
    print('N D E PP RR PR HH HKboth_subset KK_subset B K X XinclE')
    for u in [1778222,9308928,n,5**10-1,5**10+1,2**26,7**10-1,7**10+1,2**30]:
        check(u,w)
