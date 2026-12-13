"""Narrow-band checks. Odd-part sieve (2.2 GB for the largest case)."""
from radial import np, njit, M, step, primes, singular, csv

@njit
def spf(N,ps):
    v=np.zeros(N//2,np.int32)
    for p in ps[1:]:
        if p*p>=N: break
        for i in range((p*p)//2,len(v),p):
            if v[i]==0: v[i]=p
    return v

@njit
def tot(x,v):
    s=x
    while x>1:
        p=v[x//2] or x
        s=s//p*(p-1)
        while x%p==0: x//=p
    return s

@njit
def rough_c(x,v,L,z,side):
    t=np.empty(256)
    sign=np.empty(256)
    t[0]=0.
    sign[0]=1
    n=1
    mu=1
    y=M.log(x)/L
    while x>1:
        p=v[x//2] or x
        x//=p
        if p<=z or x%p==0: return 0.
        mu=-mu
        for j in range(n):
            t[j+n]=t[j]+M.log(p)/L
            sign[j+n]=-sign[j]
        n*=2
    s=0.
    for j in range(n):
        if side==1: s-=sign[j]*step((.26-t[j])/.07)
        else: s-=sign[j]*step((.49-t[j])/.06)*(y-t[j])
    if side==2 and n==2: s+=y
    return s*mu

@njit
def calc(N,ps,v,low,high):
    L=M.log(N)
    z=M.exp(.35*L**.8)
    pre=np.zeros(int(N**.26)+1)
    for d in range(1,len(pre),2):
        m=d; u=1
        while m>1:
            p=v[m//2] or m
            m//=p
            u=-u
            if m%p==0: u=0;break
        pre[d]=u*step((.26-M.log(d)/L)/.07)
    real=rand=base=tag=0.
    cnt=0
    for p in ps[1:]:
        if p>N**high: break
        b=p
        while b<=N**high:
            if b>N**low:
                cnt+=1
                for d in range(1,len(pre),2):
                    if pre[d]==0.: continue
                    l=b*d
                    c=M.log(p)*pre[d]
                    if M.gcd(l,N)==1: base+=c*N/(2*tot(l,v))
                    for m in range(l,N//2,2*l):
                        r=N-m
                        t=v[r//2]
                        if t:
                            x=r
                            while x%t==0: x//=t
                            if x==1:
                                real+=c*M.log(t)
                                rand+=c*M.log(t)
                        else:
                            a=c*M.log(r)
                            real+=a
                            # A reproducible independent-looking half sample per prime.
                            h=np.uint64(r) + np.uint64(20261212+N)
                            h=(h^(h>>np.uint64(30)))*np.uint64(0xbf58476d1ce4e5b9)
                            h=(h^(h>>np.uint64(27)))*np.uint64(0x94d049bb133111eb)
                            if (h^(h>>np.uint64(31)))&np.uint64(1): rand+=2*a
                if b==p and b>z:
                    for q in ps:
                        if q<=N**.495: continue
                        if q>N**.499: break
                        for m in range(q*b,N//2,2*q*b):
                            if (m//b)%b==0: continue
                            # lambda(m)=-mu(m/b)
                            tag-=M.log(b)*M.log(q)*rough_c(m//b,v,L,z,1)*rough_c(N-m,v,L,z,2)
            b*=p
    return cnt,real-base,rand-base,tag

if __name__=="__main__":
    with open("bands.csv","w",newline="") as fp:
        out=csv.writer(fp)
        out.writerow("N low high count E hashHalf tag".split())
        for N in [10**7,10**8,10**9]+[2**i for i in range(22,31)]:
            ps=primes(M.isqrt(N)+2)
            v=spf(N,ps)
            for lo,hi in [(.231,.24),(.24,.249)]:
                j,*s=calc(N,ps,v,lo,hi)
                ans=[N,lo,hi,j]+[x*2/(N*singular(N)) for x in s]
                print(ans,flush=True)
                out.writerow(ans)
            fp.flush()
            del v
