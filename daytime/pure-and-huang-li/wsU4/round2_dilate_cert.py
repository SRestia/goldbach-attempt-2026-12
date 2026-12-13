"""Certified all-center bounds for the largest-factor dispersion.
Use python -B round2_dilate_cert.py 12 22 round2_dilate_cert.jsonl.
All decisions use integers. The input and output centers are even.
"""
import os
os.environ['TEMP'] = os.environ['TMP'] = os.getcwd()
for key in ('NUMBA_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import sys, math, time, json, hashlib
import numpy as np
from numba import njit
from round2_normalized import odd_logs, Q2, local
from round2_product_cert import primes_to, twin_constant, Z

# Units for 1/S, integrals, weights, absolute error, respectively.
P = 1<<20
F = 1<<27
W = 1<<22
R = 256


def up(x,y):
    return (x+y-1)//y


def ceiling_root(x, k):
    a, b = 0, 1
    while b**k < x:
        b *= 2
    while b-a>1:
        c = (a+b)//2
        if c**k < x:
            a = c
        else:
            b = c
    return b


def sqlo(u,v):
    return math.isqrt(u//v)


def sqhi(u,v):
    p = sqlo(u,v)
    return p+int(p*p*v < u)


@njit(cache=False)
def logli(l,s,n):
    # f and its integral from s. A global lower correction delta is
    # made by the caller. Convexity makes the trapezoid an upper bound.
    fl = np.zeros(n+1,np.int64)
    fh = np.zeros(n+1,np.int64)
    tl = np.zeros(n+1,np.int64)
    th = np.zeros(n+1,np.int64)
    for i in range(s,n+1):
        fl[i] = F*Q2//(l[i]+1)
        fh[i] = (F*Q2+l[i]-2)//(l[i]-1)
        if i>s:
            tl[i] = tl[i-1]+(fl[i-1]+fl[i])//2
            th[i] = th[i-1]+(fh[i-1]+fh[i]+1)//2
    return fl,fh,tl,th


def params(x,ps,l):
    z = ceiling_root(x,10)
    y = ceiling_root(x**23,100)
    g = 1<<30
    yg = ceiling_root(x**23*g**100,100)
    # y_1=X^.23 is never an integer at these powers of 2.
    assert (y-1)*g<yg-1<yg<y*g
    s = y-1
    delta = up(F*Q2**2,8*s*(int(l[s])-1)**2)
    integ = logli(l,s,x//z+3)
    fl,fh,tl,th = integ
    def start(h):
        v, rem = divmod(h,g)
        return (int(tl[v])-delta+rem*int(fl[v+1])//g,
                int(th[v])+up(rem*int(fh[v]),g))
    ps0 = [int(p) for p in ps if z<=p and int(p)**2<x]
    args = []
    def add(facs):
        m = math.prod(facs)
        p = facs[-1]
        c = 2-sum(d<y for d in facs)
        if c<=0 or m*(2*p+1)>2*x:
            return
        if (2*p+1)**100 > x**23*2**100:
            h0 = h1 = (2*p+1)*g//2
            n0 = up(m*(2*p+1),2)
            qmin = p+1
        else:
            h0,h1 = yg-1,yg
            n0 = ceiling_root(x**23*m**100,100)
            qmin = y
        if n0>x:
            return
        hn = start(h0)[0]
        hx = start(h1)[1]
        num = math.prod(d-1 for d in facs)
        den = math.prod(d-2 for d in facs)
        d = c*W
        if m*m>=x:
            al = ah = wl = wh = d
        else:
            al,ah = sqlo(d*d*x,m*m),sqhi(d*d*x,m*m)
            wl,wh = sqlo(d*d*m*m,x),sqhi(d*d*m*m,x)
        # Lower cut in q is ceil(max(X^.23,P+(m)+1/2)).
        args.append((m,facs[0],p,qmin,n0,hn,hx,num,den,al,ah,wl,wh))
    for i,p in enumerate(ps0):
        add([p])
        for j in range(i+1,len(ps0)):
            q = ps0[j]
            if p*q*q>x:
                break
            add([p,q])
    args.sort()
    assert sum(row[10] for row in args)<1<<62
    assert all(row[0]<=65536 and row[8]<=row[7]<=row[0] and
               0<row[11]<=row[12]<=2*W for row in args)
    return np.array(args,dtype=np.int64),integ,delta


@njit(cache=False)
def part(lo,hi,args,ps,pi,logs,slo,shi,fl,fh,tl,th,delta):
    # Index of the center N is N/2.
    size = hi-lo+1
    al = np.zeros(size,np.int64)
    ah = np.zeros(size,np.int64)
    bl = np.zeros(size,np.int64)
    bh = np.zeros(size,np.int64)
    for row in args:
        m,p1,p2,qmin,n0,hn,hx,num,den,lA,hA,lB,hB = row
        a = max(lo,(n0+1)//2)
        if a>hi:
            continue
        C = np.zeros(size,np.int64)
        for j in range(pi[qmin-1],pi[(2*hi-3)//m]):
            shift = m*ps[j]
            first = pi[max(0,2*a-shift-1)]
            last = pi[2*hi-shift]
            off = (shift+1)//2-lo
            for k in range(first,last):
                C[off+(ps[k]>>1)] += logs[k]
        for i in range(a-lo,size):
            n = 2*(lo+i)
            al[i] += lA
            ah[i] += hA
            c = C[i]
            # For positive terms log p > 1. Thus the number of terms
            # is <= ceil(c/(Q2-1)). Inverse singular series is < 1.
            bnd = (c+Q2-2)//(Q2-1)
            if c+bnd >= (1<<42):
                raise ArithmeticError('count cap')
            cl = (c-bnd)*slo[i]//P
            ch = ((c+bnd)*shi[i]+P-1)//P
            if n%p1!=0 and n%p2!=0:
                t = n//m
                r = n-t*m
                il = max(0,tl[t]-delta+r*fl[t+1]//m-hx)
                ih = max(0,th[t]+(r*fh[t]+m-1)//m-hn)
                # il,ih have denominator F, convert to denominator Q2.
                d = den*(F//Q2)
                el = il*num//d
                eh = (ih*num+d-1)//d
                cl,ch = cl-eh,ch-el
            e0 = max(0,cl,-ch)//(Q2//R)
            e1 = (max(abs(cl),abs(ch))+Q2//R-1)//(Q2//R)
            if e1>(1<<28) or e0>e1:
                raise ArithmeticError('error cap')
            # Accumulate (2 c_m u_m) (R |E_m|/S)^2. Split before
            # multiplying to stay well inside signed int64.
            v = e0*e0
            bl[i] += (v//W)*lB+((v%W)*lB)//W
            v = e1*e1
            bh[i] += (v//W)*hB+((v%W)*hB+W-1)//W
            if bh[i]>(1<<62):
                raise ArithmeticError('energy cap')
    return al,ah,bl,bh


def solve(k,tc,chunk=32768):
    x = 1<<k
    ps = primes_to(x)[1:]
    pi = np.zeros(x+1,np.int32)
    pi[ps] = 1
    np.cumsum(pi,out=pi)
    l = odd_logs(x)
    args,integ,delta = params(x,ps,l)
    num,den,_ = local(x,ps)
    slo = np.array([int(b)*Z*P//(int(a)*tc[1]) for a,b in zip(num,den)],dtype=np.int64)
    shi = np.array([up(int(b)*Z*P,int(a)*tc[0]) for a,b in zip(num,den)],dtype=np.int64)
    assert 0<slo.min() and shi.max()<=P
    rec = dict(k=k,count=x//4,slopes=len(args),fail=0,unknown=[],
               upper=0,lower=0,last_fail=0)
    digest = hashlib.sha256()
    for j in range(0,x//4,chunk):
        lo = x//4+j+1
        hi = min(lo+chunk-1,x//2)
        z = part(lo,hi,args,ps,pi,l[ps],slo[j:],shi[j:],*integ,delta)
        for data in z:
            digest.update(data.tobytes())
        for i,vals in enumerate(zip(*z)):
            n = 2*(lo+i)
            a,b,c,d = map(int,vals)
            assert 0<=a<=b and 0<=c<=d
            low = a*c*(int(l[n])-1)**2
            high = b*d*(int(l[n])+1)**2
            denom = 4*W*R**2*(n*Q2)**2
            if low*100>16*denom:
                rec['fail'] += 1
                rec['last_fail'] = n
            elif high*100>16*denom:
                rec['unknown'].append(n)
            bot = low*10**6//denom
            top = up(high*10**6,denom)
            if bot>rec['lower']:
                rec.update(lower=bot,lower_n=n)
            if top>rec['upper']:
                rec.update(upper=top,upper_n=n)
    rec['digest']=digest.hexdigest()
    return rec


if __name__=="__main__":
    k0,k1=map(int,sys.argv[1:3])
    assert 12<=k0<=k1<=24
    tc = twin_constant()
    with open(sys.argv[3],"x",encoding="ascii") as f:
        for k in range(k0,k1+1):
            t0=time.perf_counter()
            rec=solve(k,tc)
            rec["seconds"]=round(time.perf_counter()-t0,3)
            print(json.dumps(rec),file=f,flush=True)
            print(rec["k"],rec["fail"],len(rec["unknown"]),rec["lower"],
                  rec["upper"],rec["upper_n"],rec["seconds"],flush=True)
