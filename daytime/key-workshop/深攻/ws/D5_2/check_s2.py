"""D5_2. Run from this directory with D:/anaconda/python.exe -B check_s2.py."""
import os
os.environ["OMP_NUM_THREADS"] = os.environ["NUMBA_NUM_THREADS"] = "1"
import csv
import math as m
import numpy as np
from numba import njit

a, d = .25, .79
def f(x):
    return m.expm1(-a*x)/m.expm1(-d*x)
gamma = d/a*f(.5)**2
beta = d/a*f(1)*gamma
S2 = 1.3203236316937392
names = ["true", "U", "lambda", "HA2", "ind", "CC4", "CC32", "HA2_full", "CC6", "allCC8"]

@njit
def sieve(n):
    sp = np.zeros(n//2, np.int32)
    for p in range(3, int(m.sqrt(n))+1, 2):
        if sp[p//2] == 0:
            for i in range(p*p//2, n//2, p):
                if sp[i] == 0:
                    sp[i] = p
    return sp

@njit
def weights(k, sp, L, z, z0):
    lam, mu, om = 1, 1, 0
    x, y = L/a, L/d
    r = k
    pmin = sp[k//2] or k
    while r > 1:
        p = sp[r//2] or r
        t = m.log(p)/L
        x *= -m.expm1(-a*t)
        y *= -m.expm1(-d*t)
        om += 1
        r //= p
        lam, mu = -lam, -mu
        while r % p == 0:
            r //= p
            mu, lam = 0, -lam
    return x, y, lam, mu, pmin>z, pmin>z0, om, pmin==k

@njit
def sums(n, sp, q, L, z, z0, inv, seed):
    np.random.seed(seed)
    total = np.zeros((2, 10))
    bins = np.zeros((2, 10, q))
    cross = np.zeros((2, 2, q))
    pp, cc, hit4, hit32, hit6 = 0, 0, 0, 0, 0
    G, penalty = 0., 0.
    left, right = np.ones(10), np.ones(10)
    for k in range(3, n//2, 2):
        r = n-k
        if n & (n-1) and m.gcd(k,n)!=1:
            continue
        x = weights(k,sp,L,z,z0)
        y = weights(r,sp,L,z,z0)
        p, s = x[7],y[7]
        il = 2*np.random.randint(2) if p else 1
        ir = 2*np.random.randint(2) if s else 1
        left[4],right[4] = il,ir
        left[1],right[1] = il,2-il if p and s else ir
        left[2],right[2] = 1+x[2],1+y[2]
        if p and s:
            pp += 1
            G += m.log(k)*m.log(r)
        t4, t32, t6, t8 = 1, 1, 1, 1
        eligible = min(x[6],y[6]) >= 2 and x[3]*y[3]!=0
        if eligible:
            v = np.random.randint(96)
            t8 = 8*(v<12)
        if x[4] and y[4] and eligible:
            cc += 1
            t4, t32, t6 = 4*(v<24), 32*(v<3), 6*(v<16)
            hit4 += v<24
            hit32 += v<3
            hit6 += v<16
            penalty += beta*x[1]*y[1]-x[0]*y[0]
            assert x[0]*y[0] <= (gamma**2+1.e-12)*x[1]*y[1]
        left[5],right[5],left[6],right[6] = t4,t4,t32,t32
        left[8],right[8],left[9],right[9] = t6,t6,t8,t8
        h = inv*x[5]*(1+y[3]*y[5])
        i, j = k%q, r%q
        for b in range(2):
            X, Y = (x[0],y[0]) if b==0 else (x[1],y[1])
            for t in range(10):
                if t == 3 or t == 7:
                    total[b,t] += h*Y
                    bins[b,t,i] += 2*h
                else:
                    total[b,t] += X*left[t]*Y*right[t]
                    bins[b,t,i] += X*left[t]
                    bins[b,t,j] += Y*right[t]
            cross[b,0,j] += Y
            cross[b,1,j] += Y
            cross[b,1,i] += X
    return total,bins,cross,pp,cc,hit4,hit32,hit6,G,penalty

def sample(n):
    # Same endpoint convention as P3_G8: exclude 1 and n-1.
    assert n <= 10**8 and n%2 == 0
    sp = sieve(n)
    L = m.log(n)
    power = (n & (n-1)) == 0
    if power:
        K = L**2*m.log(L)
        q = 2**m.floor(m.log2(n/K))
        S = S2
        phi = n//2
    else:
        K = m.exp(3*m.log(L)**2)
        assert K>n and n%4==2 and not sp[n//4]
        q, S, phi = 1, S2*(n//2-1)/(n//2-2), n//2-1
    z, z0 = m.exp(.35*L**.8), m.exp(m.sqrt(L))
    inv = 2*m.prod(p/(p-1) for p in range(3,int(z0)+1,2) if not sp[p//2])
    seed = 20261212+n
    Q, bins, cross, pp, cc, h4, h32, h6, G, penalty = sums(n,sp,q,L,z,z0,inv,seed)
    Q *= 2/(n*S)
    low = np.zeros_like(Q)
    main = np.zeros_like(Q)
    for b in range(2):
        for i in range(len(names)):
            F = bins[b,i]
            T = cross[b,int(i==7)] if i in (3,7) else F
            main[b,i] = F.sum()*T.sum()/(n*S*phi)
            if power:
                low[b,i] = (q/n)*np.sum(F[1::2]*T[:0:-2])/(n*S)
                if i not in (3,7):
                    assert abs(low[b,i]-main[b,i]) <= (q/n)*F[1::2].var()*q/2/(n*S)+1.e-11
    H = Q-low
    def diff(M):
        return M[0]-beta*M[1]
    # Symmetric transition from 5e-9 to 1e-8 on both edges.
    J = 1-1.5e-8
    cut = .30-(1-beta)*J**2*n/(phi*S)
    print(n, q if power else 0, round(cut,6), "pp/cc/4/32/6",pp,cc,h4,h32,h6)
    for i,name in enumerate(names):
        print(name,*(round(diff(M)[i],6) for M in (Q,low,main,H)))
        yield [n,seed,name,K,q if power else 0,cut,pp,cc,h4,h32,h6,2*G/(n*S),2*penalty/(n*S),
               *Q[:,i],*low[:,i],*main[:,i],*H[:,i],diff(Q)[i],diff(low)[i],diff(H)[i]]

if __name__ == '__main__':
    print("beta/gamma/gap",beta,gamma,beta-gamma**2)
    print("lambda",(-m.expm1(-a))**2-beta*(-m.expm1(-d))**2)
    with open('s2.csv','w',newline='',encoding='utf-8') as out:
        w = csv.writer(out)
        w.writerow("N seed model K q_or_0 cut pairs cc hit4 hit32 hit6 G penalty Q_a Q_d low_a low_d principal_a principal_d H_a H_d T low_diff Hdiff".split())
        for N in (2**20,2**22,2**24,2**26,2000006):
            w.writerows(sample(N))
            out.flush()
