"""Deterministic checks for CN_T5N2. Run with python -B and OMP_NUM_THREADS=1."""
from math import log, comb, prod, isqrt, fsum, exp, cos, sin, pi
from fractions import Fraction
from random import Random

N = 20000
limit = 30000
factors = [{} for _ in range(limit + 1)]
primes = []
for p in range(2, limit + 1):
    if not factors[p]:
        primes.append(p)
        a = p
        while a <= limit:
            for j in range(a, limit + 1, a):
                factors[j][p] = factors[j].get(p, 0) + 1
            a *= p

def tau(n, k):
    return prod(comb(e + k - 1, e) for e in factors[n].values())

mu = [(-1)**len(f) if all(e == 1 for e in f.values()) else 0 for f in factors]
lam = [(-1)**sum(f.values()) for f in factors]
P = set(primes)
W = [log(n) if n in P else 0 for n in range(limit + 1)]
Lambda = [log(next(iter(f))) if len(f)==1 else 0 for f in factors]
least = [min(f, default=limit+1) for f in factors]
half = range(1, N//2)
y = .0004
for c in (1,2,3,5,7,4,9,25):
    v = [2*pi*y*Lambda[n]*exp(-2*pi*n*y) for n in range(limit+1)]
    s = complex(*(fsum(a*fn(2*pi*(n%c)/c) for n,a in enumerate(v)) for fn in (cos,sin)))
    print('c',c,(s*s).real)

for z in (5,11,23):
    k = int(log(N)/log(z))+1
    rough = [n for n in range(1,N+1) if least[n]>z]
    mass = sum(comb(k,b)*sum(tau(n,b-1) for n in rough) for b in range(2,k+1))
    for n in rough:
        assert mu[n] == sum((-1)**(b-1)*comb(k,b)*tau(n,b-1) for b in range(1,k+1))
        t = sum(Fraction((-1)**(a-1)*comb(k,a)*tau(n,a),a) for a in range(1,k+1))
        if n>1:
            assert t == (Fraction(1,next(iter(factors[n].values()))) if len(factors[n])==1 else 0)
    print('z K count mass lograte', z,k,len(rough),mass,log(mass/N)/k)

z = 11
V = prod(1-1/p for p in primes if p<=z)
M = .6601618158468696*4/3*N/log(N)
print('M',M)
both = [m for m in half if min(least[m],least[N-m])>z]
for name,src in [('w',W),('Lambda',Lambda)]:
    for label,domain in [('all m',half),('both rough',both)]:
        b = fsum(src[m]*mu[N-m] for m in domain if least[N-m]>z)/2
        rr = fsum(src[m]*src[N-m] for m in domain)
        print(name,label,'B0 Rhalf',b,rr)
print('HA2',fsum((1+mu[N-m])*mu[N-m] for m in both)/(2*V))

def convolution(x, y):
    out = [0]*(N+1)
    for i in range(1,N+1):
        if x[i]:
            for j in range(1,N//i+1):
                out[i*j] += x[i]*y[j]
    return out

one = [1]*(N+1)
x1 = [mu[n]*(n*n<=N) for n in range(N+1)]
x2 = [mu[n]*(n**3<=N) for n in range(N+1)]
a2 = convolution(x1,x1)
b2 = convolution(x2,x2)
a3 = convolution(b2,x2)
d2 = convolution(one,one)
T = [0]+[log(n) for n in range(1,N+1)]
I = convolution(x1,T)
J = convolution(a2,[T[n]*d2[n] for n in range(N+1)])
U2 = convolution(b2,one)
U3 = convolution(a3,d2)
for n in range(1,N+1):
    assert 3*x2[n]-3*U2[n]+U3[n]==mu[n]
    assert abs(2*I[n]-J[n]/2-Lambda[n])<1e-10
print('HB cross B0 (rows 2I,-J/2 columns -3U2,U3)')
for x,c in ((I,2),(J,-.5)):
    print([c*b*fsum(x[m]*u[N-m] for m in half if least[N-m]>z)/2 for u,b in ((U2,-3),(U3,1))])

rng = Random(5012)
U = set()
for p in primes:
    if p>=N or p==N//2:
        continue
    if N-p in P:
        if p<N//2:
            U.add(rng.choice([p,N-p]))
    elif rng.randrange(2):
        U.add(p)
ind = {p for p in primes if p<N and rng.randrange(2)}
print('control: weighted pairs, bare core, A>1 or D>1 core, B0')
for name,h in [('true',lambda n:1),('V',lambda n:int(not(n in P and N-n in P))),
               ('U',lambda n:2*int(n in U) if n in P else 1),
               ('coin',lambda n:2*int(n in ind) if n in P else 1),
               ('1+lambda',lambda n:1+lam[n]),
               ('composite2',lambda n:1+int(n not in P and N-n in P and n>N//2))]:
    def weight(m):
        return h(m)*h(N-m)
    pairs = fsum(weight(m)*W[m]*W[N-m] for m in half)
    core = -fsum(weight(m)*J[m]*U3[N-m] for m in half if least[N-m]>z)/4
    tail = -fsum(weight(m)*(J[m]*U3[N-m]-T[m]*d2[m]*d2[N-m]) for m in half if least[N-m]>z)/4
    b0 = fsum(weight(m)*W[m]*mu[N-m] for m in half if least[N-m]>z)/2
    print(name,pairs,core,tail,b0)

edges = []
for m in both:
    r = N-m
    if len(factors[m])==len(factors[r])==2 and mu[m]==mu[r]==1:
        p,q = sorted(factors[m])
        u,v = sorted(factors[r])
        if q*q>N and p**3<=N and u**3<=N<v**3:
            assert U3[r]==-2 and abs(J[m]-4*log(p))<1e-10
            edges.append((m,r,p,q,u,v))
print('paired semiprimes',len(edges),edges[:4])
print('double multiplier 2: delta D11 and delta core',3*len(edges),6*fsum(log(x[2]) for x in edges))
