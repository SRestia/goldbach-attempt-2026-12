"""Resolve small undecided centers of the largest-factor certificate.
Read JSONL from the integer pass, emit a separate fresh file.
python -B round2_refine.py round2_dilate_cert.jsonl round2_refine.jsonl
"""
import math, functools, sys, json, itertools, bisect

B = 10**24
def ceil(a,b):
    return (a+b-1)//b


def primes(x):
    tab = bytearray([1])*(x+1)
    tab[0] = tab[1] = 0
    for i in range(2,math.isqrt(x)+1):
        if tab[i]:
            for j in range(i*i,x+1,i):
                tab[j] = 0
    return [i for i in range(3,x+1) if tab[i]]


def lognorm(n,d):
    assert d<=n<=2*d
    v,w = n-d,n+d
    a,b = v,w
    u = 0
    for k in range(32):
        u += 2*B*a//((2*k+1)*b)
        a *= v*v
        b *= w*w
    # 2 * geometric series beginning at 3^-65, multiplied by B, < 1.
    assert 9*B < 4*3**65
    return u,u+33


ell2 = lognorm(2,1)
@functools.lru_cache(maxsize=None)
def log(n,d=1):
    assert n>=d
    j = 0
    while n>=2*d:
        j += 1
        d *= 2
    a,b = lognorm(n,d)
    return j*ell2[0]+a,j*ell2[1]+b


@functools.lru_cache(maxsize=None)
def anti(l,h):
    # Integral primitive, in the variable z=log t. The constant cancels.
    assert B<l<=h<=12*B
    a,b = log(l,B)[0],log(h,B)[1]
    u,v = B,B
    for j in range(1,81):
        u = u*l//(B*j)
        v = ceil(v*h,B*j)
        a += u//j
        b += ceil(v,j)
    assert 2*B*12**81 < math.factorial(81)
    return a,b+1


def twin(ps,top):
    a = b = 2*B
    for p in ps:
        d = (p-1)**2
        a = a*(d-1)//d
        b = ceil(b*(d-1),d)
    return a*(top-1)//top,b


def sample(n,ps,base):
    k = (n-1).bit_length()
    assert 12<=k<=16
    x = 2**k
    y100 = x**23
    ly = 23*k*ell2[0]//100,ceil(23*k*ell2[1],100)
    a,b = base
    for p in ps:
        if p>n:
            break
        if n%p==0:
            a,b = a*(p-1)//(p-2),ceil(b*(p-1),p-2)
    P = set(ps[:bisect.bisect_right(ps,n)])
    possible = sorted(d for d in P if d*d<n and d**10>=x)
    a0=a1=b0=b1=0
    for j in [1,2]:
        for facs in itertools.combinations(possible,j):
            p = facs[-1]
            c = 2-sum(t**100<y100 for t in facs)
            m = math.prod(facs)
            if c==0 or n**100 < m**100*y100 or 2*n<m*(2*p+1):
                continue
            if (2*p+1)**100>=2**100*y100:
                lh=log(2*p+1,2)
            else:
                lh=ly
            mlo,mhi=anti(*log(n,m))
            hlo,hhi=anti(*lh)
            num=math.prod(t-1 for t in facs)
            den=math.prod(t-2 for t in facs)
            il,ih=max(0,mlo-hhi)*num//den,ceil((mhi-hlo)*num,den)
            if math.gcd(n,m)!=1:
                il=ih=0
            r0=r1=0
            for q in ps[bisect.bisect_right(ps,p):bisect.bisect_right(ps,(n-3)//m)]:
                if q**100>=y100 and n-m*q in P:
                    e,f=log(n-m*q)
                    r0+=e
                    r1+=f
            l=r0*B//b-ih
            h=ceil(r1*B,a)-il
            er0,er1=max(0,l,-h),max(abs(l),abs(h))
            assert 0<=er0<=er1
            w=min(B,math.isqrt((B*m)**2//x))
            wi=max(B,math.isqrt(B**2*x//(m*m)))
            a0+=c*wi
            a1+=c*(wi+1)
            b0+=c*w*er0**2
            b1+=c*(w+1)*er1**2
    lower=a0*b0*log(n)[0]**2
    upper=a1*b1*log(n)[1]**2
    den=4*n*n*B**6
    assert upper*100<=den*16 or lower*100>den*16
    return dict(k=k,n=n,lower=lower*10**9//den,upper=ceil(upper*10**9,den),
                fail=int(lower*100>den*16))


if __name__=="__main__":
    top=1000000
    ps=primes(top)
    base=twin(ps,top)
    with open(sys.argv[1],encoding="ascii") as f,open(sys.argv[2],"x",encoding="ascii") as g:
        for line in f:
            r=json.loads(line)
            for n in r["unknown"]:
                row=sample(n,ps,base)
                print(json.dumps(row),file=g,flush=True)
                print(row)
