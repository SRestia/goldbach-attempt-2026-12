"""Finite consistency checks for local (P6), (R3'), (R2'), (R4'). No file I/O."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd, isqrt, log, isclose, comb
from time import perf_counter

start = perf_counter()
cap = 50000
spf = list(range(cap+1))
for p in range(2, isqrt(cap)+1):
    if spf[p] == p:
        for n in range(p*p, cap+1, p):
            if spf[n] == n:
                spf[n] = p
primes = [i for i in range(2, cap+1) if spf[i] == i]
mu, om, base = [0,1], [0,0], [0,0]
for n in range(2,cap+1):
    p = spf[n]
    t = n//p
    mu.append(-mu[t] if t%p else 0)
    om.append(1+om[t])
    base.append(p if t==1 or base[t]==p else 0)

def vaughan(B):
    # "log n" is represented by the integer n, subtraction by division.
    U = int(B**.2)
    result = [F(1)]*(B+1)
    for d in range(1,B+1):
        if not mu[d]:
            continue
        for h in range(1,B//d+1):
            if d<=U:
                result[d*h] *= F(h)**mu[d]
            if base[h]:
                sign = int(h>U and d>U)-int(h<=U and d<=U)
                if sign:
                    weight = F(base[h])**(mu[d]*sign)
                    for n in range(d*h,B+1,d*h):
                        result[n] *= weight
    for n in range(1,B+1):
        if n<=U and base[n]:
            result[n] *= base[n]
        assert result[n] == (base[n] or 1)
    print('Vaughan coefficient checks',B)

def energy():
    blocks = pairs = 0
    for ell in [p for p in primes if 401<=p<=20000][::29]:
        for M in (int(ell**.2),int(ell**.35),isqrt(ell)):
            inv = {x:pow(x,-1,ell) for x in range(M,2*M)}
            reps = defaultdict(list)
            for x in inv:
                for y in inv:
                    reps[(inv[x]+inv[y])%ell].append((x,y))
            assert 0 not in reps
            B = isqrt(ell//M)
            for z,sol in reps.items():
                a = pow(z,-1,ell)
                for v in range(1,B+1):
                    u = (v*a+ell//2)%ell-ell//2
                    if abs(u)*B<=ell:
                        break
                assert 0<abs(u)*B<=ell
                for x,y in sol:
                    j,r = divmod(v*x*y-u*(x+y),ell)
                    assert not r and abs(j)<=4*B*M*M/ell+4*M/B
                    assert (v*x-u)*(v*y-u)==u*u+j*v*ell
                    assert (u*u+j*v*ell)%ell
            diffs = Counter((x-y)%ell for x in inv.values() for y in inv.values())
            assert sum(n*n for n in diffs.values())==sum(len(s)**2 for s in reps.values())
            pairs += M*M
            blocks += 1
    print('energy blocks / ordered pairs',blocks,pairs)

def local():
    count = 0
    for p in primes[1:11]:
        for N in range(1,p):
            q = N%p+1
            if q==p:
                q=1
            invq = pow(q,-1,p)
            events = Counter((d==0, t==0, (N-d*t)*invq%p==0)
                             for d in range(p) for t in range(p))
            assert events[(True,True,False)]==1
            assert events[(False,False,True)]==p-1 and len(events)==5
            assert events[(True,False,False)]==events[(False,True,False)]==p-1
            assert events[(False,False,False)]==(p-1)*(p-2)
            for k in (1,p-1,p+1):
                assert sum(c!=0 and (N-c*k)%(p*p)!=0 for c in range(p*p))==p*p-2
            count+=1
    for n in range(30):
        for j in range(0,18,2):
            assert sum((-1)**i*comb(n,i) for i in range(j+1))>=int(n==0)
    print('local density cases / Bonferroni',count,270)

def real(H):
    N=H*H
    I=range((3*H+3)//4,4*H//5+1)
    weights=[t for t in I if base[t] and gcd(t,N)==1]
    Q=[q for q in I if mu[q] and gcd(q,N)==1]
    totals=Counter()
    bycell=defaultdict(list)
    for q in Q:
        for t in weights:
            if gcd(t,q)>1:
                continue
            d = I.start + (N*pow(t,-1,q)-I.start)%q
            if d not in I or gcd(d,N)>1 or not mu[d]:
                continue
            k,r=divmod(N-d*t,q)
            assert r==0 and 20*k>=9*H and 12*k<=7*H and gcd(k,N)==1
            if not mu[k] or gcd(k,q)>1 or om[k]>2:
                continue
            bycell[q,k].append((d,t))
    rows=defaultdict(list)
    for (q,k),sol in bycell.items():
        if any(base[t]==t and d!=t for d,t in sol):
            assert len({mu[d] for d,t in sol})==1 and all(base[t]==t for d,t in sol)
        C=sum(mu[d]*log(base[t]) for d,t in sol)
        assert abs(C)<=log(N)
        rows[q,om[k]].append((k,mu[k]*C))
    for (q,j),row in rows.items():
        pos=sum(max(0,w) for k,w in row)
        neg=sum(max(0,-w) for k,w in row)
        T=pos+neg
        signed=sum(w for k,w in row)
        assert isclose(pos-neg,signed,abs_tol=1e-9)
        part=peak=0
        for k,w in sorted(row,reverse=True):
            part+=w
            peak=max(peak,abs(part))
        assert abs(signed)-1e-9<=peak<=T+1e-9
        # Joint sign depends on the cell, so it is outside the separated weights.
        aligned=sum((1 if w>=0 else -1)*w for k,w in row)
        assert isclose(aligned,T,abs_tol=1e-9)
        far=sum(abs(v*w) for k,v in row for h,w in row if abs(k-h)>H/log(N)**8)
        assert isclose(far+sum(w*w for k,w in row),T*T,abs_tol=1e-7)
        totals[j,'T']+=T
        totals[j,'D']+=abs(signed)
        totals[j,'far']+=far
        totals[j,'cells']+=len(row)
    print('H',H,'q',len(Q),'j / cells / mass / abs diff / far')
    for j in [1,2]:
        print(j,*(round(totals[j,key],3) for key in ('cells','T','D','far')))

def shadow():
    H=32768
    N=H*H
    I=range(3*H//4,4*H//5+1)
    signs=[]
    for q in (24869,25187):
        assert q in I and mu[q] and gcd(q,N)==1
        for k in (16273,17891):
            assert spf[k]==k and 20*k>=9*H and 12*k<=7*H and gcd(k,N*q)==1
            n=N-q*k
            sol=[(n//t,t) for t in I if base[t] and n%t==0 and n//t in I]
            assert gcd(n,N)==1 and sol and all(base[t]==t and d!=t and mu[d] for d,t in sol)
            assert len({mu[d] for d,t in sol})==1
            signs.append(mu[sol[0][0]])
            print('shadow',q,k,sol,'sign C',signs[-1])
    assert signs[0]*signs[3] != signs[1]*signs[2]

if __name__ == '__main__':
    vaughan(8000)
    energy()
    local()
    for h in (4096,10010,16384):
        real(h)
    shadow()
    print('OK',round(perf_counter()-start,3),'seconds')
