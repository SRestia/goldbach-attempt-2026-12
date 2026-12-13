"""Run after rx2.py with -B. Bounds and direct certificates."""
from rx2 import lo,hi,pr,gm,np,left,weights,omega,sign,log,csv
F=np.load('signed.npy')
assert len(F)==(hi-lo)//2
# Bound S to fixed precision with a telescoping integer tail.
scale=10**18
bl=bh=2*scale
for p in pr:
    bl-= (bl+(p-1)**2-1)//(p-1)**2
    bh-= bh//(p-1)**2
bl=bl*(hi-2)//(hi-1)
print('base',bl,bh,flush=True)
num=np.ones(hi//2,dtype=np.int32)
den=num.copy()
for p in pr:
    if p>=hi//2:break
    num[p::p]*=p-1
    den[p::p]*=p-2
unit=10**12
def bounds(n,t):
    if t<0:
        a,b=bounds(n,-t)
        return -b,-a
    # nearest MPFR log at precision 128, with two spare fixed-point units
    l=int(gm.log(gm.mpfr(n))*unit)
    u=t*int(den[n//2])
    v=2*n*int(num[n//2])
    return (u*(l-2)**2*scale*10**10//(v*bh*unit**2),
            1+u*(l+2)**2*scale*10**10//(v*bl*unit**2))

def direct(n):
    a,b=left(n//2),n//2-left(n//2)
    s=slice(a,b)
    p,u,v,j=[x[s] for x in weights(n)]
    r=abs(v)
    w=u*sign[s]
    def br(x,y): return int((x*y[::-1]).sum())
    A2,D,G,T,X2,Y=br(p,w),br(r,j),br(p,p),br(p,j),br(p,u),br(v,j)
    assert X2-Y==int(F[(n-lo)//2])
    E1=br(p,np.maximum(0,-w)*(omega[s]%2))
    E2=br((omega[s]>=3)&(v==-1),j)
    assert A2-X2==4*G+2*T-2*E1 and D-Y==2*(T+E2)
    # Fill J-facing even slots using available odd non-P,J donors
    cnt=int(((v==-1)&~p&~j&~p[::-1]&~j[::-1]).sum())
    inc=min(cnt,(D+Y)//2)
    # K13 weighted U. Isolated points random, one endpoint per pair.
    c=2*np.random.default_rng(n).integers(0,2,len(p),dtype=np.int8)*p
    idx=np.flatnonzero(p&p[::-1])
    i=idx[2*idx<len(p)-1]
    c[len(p)-1-i]=2-c[i]
    if len(p)%2:c[len(p)//2]=0
    assert br(c,c)==0
    U2=br(c,u+4*(p.astype(np.int8)-c))-br(v+2*(p.astype(np.int8)-c),j)
    assert U2>=br(c,w)-D
    return A2,D,G,T,X2,Y,E1,E2,inc,U2

rows=[]
for j in range(16,23):
    hits=[]
    best=second=0
    for n in range(1<<j,2<<j,2):
        t=int(F[(n-lo)//2])
        if t<=0:continue
        a,b=bounds(n,t)
        assert b<=500000000 or a>500000000
        if a>500000000:
            assert b<=940000000
            hits.append(n)
        if a>best:
            second=max(second,top if best else 0)
            best,top,peak=a,b,n
        else:second=max(second,b)
    assert second<best
    print(j,len(hits),hits[-1:] or '-',peak,best,top,direct(peak),flush=True)
    for n in hits:
        d=direct(n)
        a,b=bounds(n,d[4]-d[5])
        rows.append((n,*d,a,b,*bounds(n,d[0]-d[1])))
with open('hits.csv','w',newline='',encoding='utf-8') as out:
    w=csv.writer(out)
    w.writerow('N 2A D G T 2X Y E1 E2 gain 2F_U ratioLo_1e10 ratioHi_1e10 marginLo_1e10 marginHi_1e10'.split())
    w.writerows(rows)
print('total',len(rows),'minimum margin',min(r[-2] for r in rows),'min G',min(r[3] for r in rows))
print('above .067515 and .08477',*[sum(r[-4]>v for r in rows) for v in (675150000,847700000)])
print('U and permutation above .05',*[sum(bounds(r[0],t)[0]>500000000 for r,t in zip(rows,ts)) for ts in ([r[10] for r in rows],[r[5]-r[6]+2*r[9] for r in rows])])
for v in (675150000,847700000):
    assert all(r[-3]<=v or r[-4]>v for r in rows)
for n in (103652,352448,1048576,4194304):
    d=direct(n)
    print(n,d,'F, permutation, U bounds',*[bounds(n,t) for t in (d[4]-d[5],d[4]-d[5]+2*d[8],d[9])])

# Integral checks. 128-bit MPFR on rational nodes; outward padding.
def riemann(a,b,m):
    def f(i):
        t=gm.mpfr(i)/m
        return gm.log(2-3*t)/(t*(1-t))
    middle=sum(f(i) for i in range(a+1,b))
    return (middle+f(b))/m-1e-15,(middle+f(a))/m+1e-15
c0,c1=riemann(600000,1600000,4800000)
print('C',c0,c1)
assert c0>.3630832 and c1<.3630843
print('theta=.499',gm.log(gm.mpfr(2992*497)/10**6)*1000/499,2*c1*1000/499)
print('delta',*[v*gm.log(2)*92/100 for v in riemann(2000,3200,10000)])
print('supply',gm.log(gm.mpfr(332)/192)**2*1000/1232,gm.log(2)*gm.log(gm.mpfr(14)/10))
n=60000
rho=[scale]*(n+1)
total=n*scale
for i in range(n+1,7*n+1):
    val=(total+i-1)//i
    total+=val-rho[i-n]
    rho.append(val)
I=sum((4*n*rho[6*n-j-1]+(n+j)*(7*n-j)-1)//((n+j)*(7*n-j)) for j in range(5*n//3))
print('Dickman upper rho5, rho7, I',rho[5*n],rho[7*n],I,'scale',scale)
assert I*10**6<242*scale and rho[5*n]*10**6<355*scale and rho[7*n]*10**6<scale
