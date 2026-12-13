from collections import Counter
from math import gcd
from itertools import product

I = (1, 0, 0, 1)

def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h

def adj(x):
    a, b, c, d = x
    return d, -b, -c, a

def diag(a,b):
    return a, 0, 0, b

def det(x):
    a, b, c, d = x
    return a*d-b*c

def divide(x, n):
    assert all(not t % n for t in x)
    return tuple(t//n for t in x)

def get_frame(m, s, N):
    u = -N*pow(s, -1, m) % m
    return m, u, s, (N+s*u)//m

def edge(N, p, q, a, b):
    m, u, s, v = p
    r, _, l, _ = q
    t = b*m*l-a*r*s
    if t % N:
        return None
    R = divide(mul(mul(adj(p),diag(a,b)),q),N)
    assert R[2]==t//N and det(R)==a*b
    return R

def cycle(N, p, path, stats):
    A = B = 1
    R = I
    for a,b,h,_ in path:
        A *= a
        B *= b
        R = mul(R,h)
    assert mul(p,R)==mul(diag(A,B),p)
    assert not (B-A)%N
    if A==B:
        assert R==diag(A,A)
        stats['balanced'] += 1
        return
    stats['unbalanced'] += 1
    w = (B-A)//N
    assert w
    Z = divide(tuple(v-A*t for v,t in zip(R,I)),w)
    assert det(Z)==0 and Z[0]+Z[3]==N and gcd(*Z)==1
    m, u, s, v = p
    assert Z==(-u*s,-u*v,m*s,m*v)
    assert gcd(*Z[2:])==m and gcd(Z[0],Z[2])==s
    A0 = A // gcd(A, B)
    B0 = B // gcd(A, B)
    w0 = (B0-A0)//N
    assert gcd(A0,w0)==gcd(B0,w0)==1
    if w0*w0>abs(R[0]//gcd(A,B))+abs(R[3]//gcd(A,B))+A0+B0:
        stats['automatic_trace'] += 1
    if gcd(A,B)==1:
        stats['cross_coprime'] += 1
    X, a0, b0 = I, 1, 1
    for a,b,h,g in path:
        X = mul(X,h)
        a0 *= a
        b0 *= b
        assert mul(p,X)==mul(diag(a0,b0),g)
        assert all(not x%a0 for x in mul(tuple(t*N-z for t,z in zip(I,Z)),X))
        assert all(not x%b0 for x in mul(Z,X))
        stats['prefixes'] += 1

def audit(N, lo, hi, Y):
    base = range(lo,hi)
    vertices = [get_frame(m,s,N) for m,s in product(base, repeat=2)
                if gcd(m,s)==gcd(m*s,N)==1]
    tags = [(a,b) for a,b in product(range(Y,2*Y), repeat=2)
            if gcd(a,b)==gcd(a*b,N)==1 and a!=b]
    stats = Counter()
    out = {p:[] for p in vertices}
    for p,q in product(vertices,repeat=2):
        for a,b in tags:
            W = edge(N,p,q,a,b)
            if W:
                stats['integral'] += 1
            if W and W[2]==b-a:
                out[p].append((a,b,W,q))
                stats['exact'] += 1
    def walk(p,q,stack,depth):
        if depth==0:
            return
        for k in out[q]:
            stack.append(k)
            if k[3]==p:
                cycle(N,p,stack,stats)
            walk(p,k[3],stack,depth-1)
            stack.pop()
    for p in vertices:
        walk(p,p,[],5)
    print(N,lo,hi,Y,dict(stats))
    return stats

def triangles(N):
    lo, hi = int(1.2*N**.5), int(1.7*N**.5)+1
    vs = [get_frame(m,s,N) for m,s in product(range(lo,hi),repeat=2)
          if gcd(m,s)==gcd(m*s,N)==1]
    out = {p:[] for p in vs}
    for p,q in product(vs,repeat=2):
        a,b = p[0]*q[2]-N,q[0]*p[2]-N
        if a*b<=0:
            continue
        d = gcd(a,b)
        a,b = abs(a)//d,abs(b)//d
        if min(a,b)>=3 and a!=b and max(a,b)<2*min(a,b) and gcd(a*b,N)==1:
            out[p].append((a,b,edge(N,p,q,a,b),q))
    cnt = Counter()
    for p in vs:
        for k in out[p]:
            for l in out[k[3]]:
                for j in out[l[3]]:
                    if j[3]!=p:
                        continue
                    A = k[0]*l[0]*j[0]
                    B = k[1]*l[1]*j[1]
                    marks = [k[0],k[1],l[0],l[1],j[0],j[1]]
                    if gcd(A,B)==1 and max(marks)<2*min(marks):
                        for mul_len in (1,2,3):
                            cycle(N,p,[k,l,j]*mul_len,cnt)
    print('triangles',N,dict(cnt))
    return cnt

if __name__=='__main__':
    counts=Counter()
    for args in [(37,4,13,5),(53,4,13,6),(59,4,13,7),(74,4,16,5),
                 (106,4,18,7),(71,4,14,6),(67,4,14,6),(131,7,21,7)]:
        counts.update(audit(*args))
    for N in (101,131,181,211):
        counts.update(triangles(N))
    assert counts['automatic_trace'] and counts['cross_coprime']
    print('total',dict(counts))
