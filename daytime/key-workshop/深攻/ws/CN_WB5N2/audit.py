"""WB5N2_c independent replication. Run with python -B -X utf8 audit.py."""
from math import isqrt, log, prod
import numpy as np
import mpmath as mp

mp.mp.dps=60
def bump(x):
    t=(x-mp.mpf('.25'))*5
    return mp.exp(-1/(1-t*t)) if abs(t)<1 else 0
for i in (1,2):
    val=mp.quad(lambda x:bump(x)**i,[.05,.25,.45])
    print('window moment',i,mp.nstr(val,24))
    if i==2: I=float(val)
for x,y in [('0.3','0.4'),('0.6','0.7'),('0.55','0.85')]:
    s,t=mp.mpf(x),mp.mpf(y)
    u=s+t
    q=17
    def X(a):
        return (q/mp.pi)**(1-u)*mp.fprod(mp.gamma((1+a-z)/2)/mp.gamma((a+z)/2) for z in (s,t))
    diff=(X(0)-X(1))/2
    rhs=-2*q**(1-u)*(2*mp.pi)**(u-2)*mp.gamma(1-s)*mp.gamma(1-t)*mp.cos(mp.pi*u/2)
    rhs5=q**(1-u)*mp.beta(1-s,1-t)*mp.zeta(u-1)
    print('D',x,y,*[mp.nstr(abs(v),4) for v in (diff-rhs,diff*mp.zeta(2-u)-rhs5)])
    assert max(abs(diff-rhs),abs(diff*mp.zeta(2-u)-rhs5))<mp.mpf('1e-55')

def sieve(n):
    mu=np.ones(n,dtype=int)
    prime=np.ones(n,dtype=bool)
    lam=np.ones(n,dtype=int)
    prime[:2]=False
    psi=np.zeros(n)
    for p in range(2,n):
        if not prime[p]: continue
        prime[2*p::p]=False
        mu[p::p]*=-1
        mu[p*p::p*p]=0
        h=p
        while h<n:
            psi[h]=log(p)
            lam[h::h]*=-1
            h*=p
    return prime,mu,lam,psi

def win(x):
    z=(x-.25)*5
    a=np.zeros_like(x)
    j=np.abs(z)<1
    a[j]=np.exp(-1/(1-z[j]**2))
    return a

def setup(n):
    global N,prime,mu,lam,psi,W,U,logs,S,r
    N=n
    prime,mu,lam,psi=sieve(n)
    a=np.arange(n)
    W=win(a/n)
    U=np.gcd(a,n)==1
    logs=np.log(np.maximum(a,1))
    r=(-a)%n
    S=2*.6601618158468696*prod((p-1)/(p-2) for p in range(3,n,2) if prime[p] and n%p==0)
    print('N',N,'S',S,'SI',S*I,'R/N',pair(psi,psi),'prime only',pair(psi*prime,psi*prime))

def pair(f,g,mask=True):
    return np.sum(f*g[r]*W**2*(U if mask else 1))/N

def conv(coeff,v,x):
    out=np.zeros(N)
    for a in range(1,x+1):
        if coeff[a]:
            out[a::a]+=coeff[a]*v[1:1+(N-1)//a]
    return out

def hb(x):
    g1=conv(mu,logs,x)
    g2=conv(mu,conv(np.ones(N),g1,N-1),x)
    return 2*g1-g2,g1,g2

def rel(f,g,w):
    return np.linalg.norm((f-g)*w)/np.linalg.norm(g*w)

def scan():
    print('theta X masked unmasked masked/SI unmasked/SI defect_all defect_units')
    for theta in (.05,.15,.2,.21,.25,.30,.35,.40,.45,.50):
        x=int(N**theta)
        f,g,h=hb(x)
        a,b=pair(f,f),pair(f,f,False)
        print(f'{theta:.2f} {x:3} {a:.8f} {b:.8f} {a/(S*I):.6f} {b/(S*I):.6f} {rel(f,psi,W):.6f} {rel(f,psi,W*U):.6f}')
    print('max error X=isqrt(N)',np.max(abs(f-psi)))
    x=isqrt(N//2)
    f,g,h=hb(x)
    print('HB X',x,'max error',max(abs(f-psi)),'11 12 21 22',*[pair(v,w) for v,w in [(g,g),(g,h),(h,g),(h,h)]])
    assert max(abs(f-psi))<1e-10
    print('Xprime',int(N**.5/log(N)**4))
    # One double-composite edge with nonzero g1 weights.
    j=int(np.flatnonzero((W>.30)&U&(psi==0)&(psi[r]==0)&(abs(g)>1)&(abs(g[r])>1))[0])
    print('composite edge',j,N-j,g[j],g[N-j],h[j],h[N-j])
    for v in (g,h):
        v[[j,N-j]]*=100
    print('after x100, g22 and total',pair(h,h),pair(2*g-h,2*g-h))

def spectrum():
    # A primitive element of the unit group modulo 2p.
    phi=int(U.sum())
    for g in np.flatnonzero(U):
        k=[1]
        for _ in range(phi-1): k.append(k[-1]*int(g)%N)
        if len(set(k))==phi: break
    assert set(k)==set(np.flatnonzero(U)) and k[phi//2]==N-1
    rng=np.random.default_rng(N)
    keep=rng.integers(2,size=N).astype(bool)
    pp=prime&prime[r]
    lo=pp&(np.arange(N)<N//2)
    keep[r[lo]]=~keep[lo]
    v=psi.copy()
    v[pp]*=2*keep[pp]
    cut=2*psi*keep*prime
    f=hb(isqrt(N//2))[0]
    print('primitive root',g,'PP',lo.sum(),'proper powers on PPsi',list(np.flatnonzero((psi*psi[r]>0)&~pp&(W>0)&U)))
    print('model R/N odd/N diagonal/N oddL1/N HBdef')
    for name,z in [('Lambda',psi),('HB',f),('P',psi*prime),('V',v),('Vprime',v*prime),
                   ('U',cut),('random',2*prime*psi*rng.integers(2,size=N)),
                   ('Selberg',1+lam),('SelbergLog',(1+lam)*logs)]:
        a=np.fft.fft((W*z)[k])
        b=np.fft.fft((W[r]*z)[k])
        c=a*np.conj(b)/phi/N
        odd=-2*c[1::2].sum()
        assert abs(odd-pair(z,z))<1e-11 and abs(c.sum())<1e-11
        print(name,*(f'{val:.9g}' for val in [pair(z,z),odd.real,c.sum().real,2*abs(c[1::2]).sum(),rel(psi,z,W+W[r])]))

for n in (998,2018):
    setup(n)
    spectrum()
for n in (10000,30000):
    setup(n)
    scan()

# Independent interval check. On units of 10000 the only nonzero
# coefficients of mu_{<=6} are at 1 and 3.
iv=mp.iv
iv.dps=32
def tau(k):
    return 2*sum(k%d==0 for d in range(1,isqrt(k)+1))-(isqrt(k)**2==k)
def short_f(k):
    v=(4-tau(k))*iv.log(k)/2
    if k%3==0: v+=(tau(k//3)-2)*iv.log(k//3)
    if k%9==0: v-=tau(k//9)*iv.log(k//9)/2
    return v
total=iv.mpf(0)
for m in range(501,4500,2):
    if m%5==0: continue
    t=iv.mpf(m-2500)/2000
    total+=short_f(m)*short_f(10000-m)*iv.exp(-2/(1-t*t))
print('interval N=10000 X=6',total/10000)
assert total/10000 < -iv.mpf('0.02185')
