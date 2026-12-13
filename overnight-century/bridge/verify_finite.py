"""B5 的严格区间核验。仅用有理数，所有对数均由正项级数上下夹。"""
from fractions import Fraction as Q
from functools import lru_cache

S = 10**10
@lru_cache(None)
def log_pair(y):
    assert 1 <= y <= 4
    z = (y - 1) / (y + 1)
    # y 总是 Fraction
    assert isinstance(z, Q)
    t = z
    p = Q(0)
    for k in range(26):
        p += 2*t/(2*k+1)
        t *= z*z
    tail = 2*t/53/(1-z*z)
    return Q(int(S*p), S), Q(int(S*(p+tail))+1, S)

@lru_cache(None)
def r_pair(x):
    assert Q(1,8) <= x <= Q(1,2)
    return log_pair(1/(1-2*x) if x <= Q(3,8) else 7-8*x)

def bounds(name, lo, hi):
    print(name, Q(int(S*lo), S), Q(int(S*hi)+1,S),
          " decimal display ", float(lo), float(hi))

h=Q(1,10000)
lower=upper=Q(0)
for i in range(1250,5000):
    x=i*h
    y=x+h
    lo=min(r_pair(x)[0],r_pair(y)[0])
    hi=max(r_pair(x)[1],r_pair(y)[1])
    lower += Q(int(S*h*lo/y/(1-y)),S)
    upper += Q(int(S*h*hi/x/(1-x))+1,S)
bounds("I", lower,upper)
bounds("lambda",Q(3,2)/upper,Q(3,2)/lower)
lam=Q(934,1000)
assert Q(3,2)/lower < lam
assert lam*r_pair(Q(328,1000))[1] < 1
C=log_pair(Q(3,2))[0]
max_A=(lam*r_pair(Q(3,8))[1]-1)/C
print("unbalanced triple density below",float(max_A))
assert max_A < Q(73,100)

h=Q(1,1000)
a=Q(2,5)
xi=Q(0)
best=Q(0)
for i in range(131,300):
    x=i*h
    y=x+h
    tot=lam*r_pair(y)[1]
    for j in range(328,500):
        u=j*h
        v=u+h
        if not (a*u <= y and x <= (1-a)*v):
            continue
        e=max(Q(0),lam*max(r_pair(u)[1],r_pair(v)[1])-1)
        assert u>y
        term=h*e*(1-y)/(1-u)/(u-y)/C
        tot += Q(int(S*term)+1,S)
    if tot > best:
        best=tot
        xi=x
print("maximum outward bound",best," decimal display ",float(best)," cell begins at",xi)
assert best<Q(98,100)
print("B5 finite support bounds checked")

