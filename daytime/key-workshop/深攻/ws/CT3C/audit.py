"""Independent CT3C check. Run with D:/anaconda/python.exe -I -B audit.py."""
import os
for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"
import math
import numpy as np

N = 20_000_000
H, W = N // 2, 65536
L = math.log(N)
z, U = math.exp(.35 * L ** .8), round(N ** (1/3))
prime = np.ones(N + 1, bool)
prime[:2] = False
residual = np.arange(N + 1, dtype=np.int32)
mu = np.ones(N + 1, dtype=np.int8)
rough = np.ones(N + 1, bool)
rough_u = np.ones(H, bool)
for p in range(2, math.isqrt(N) + 1):
    if not prime[p]:
        continue
    prime[p*p::p] = False
    residual[p::p] //= p
    mu[p::p] *= -1
    mu[p*p::p*p] = 0
    if p <= z:
        rough[p::p] = False
    if p <= U:
        rough_u[p::p] = False
mu[residual > 1] *= -1
del residual
F = (mu[:H:-1] * rough[:H:-1]).astype(float)
F[0] = 0
S = F != 0
gp = np.flatnonzero(prime[:H] & prime[:H:-1])
cand = np.flatnonzero(~prime[:H] & prime[:H:-1] & rough_u & (np.arange(H)>1))
c = 2*np.log(gp).sum()/np.log(cand).sum()
nu = F.copy()
nu[gp] += 2
nu[cand] -= c
rnd = np.random.default_rng(12345).choice([-1.,1.], size=H) * S
print("N z U GP candidates c", N,z,U,len(gp),len(cand),c)
print("Delta small, Delta -I2 opposite", 2*np.log(gp[gp<=U]).sum())
print("Delta I1", 2*np.log(gp).sum()-c*np.log(cand).sum())
print("mu global", F.sum()/S.sum())
starts = np.arange(0,H,W)
counts = np.add.reduceat(S.astype(np.int64), starts)
means = np.add.reduceat(F, starts)/counts
pr = np.flatnonzero(prime[U+1:H])+U+1
# Generate unordered products once, then emit the two orientations if distinct.
i,j = [], []
for p in pr[pr<=math.isqrt(H-1)]:
    q = pr[pr.searchsorted(p):pr.searchsorted((H-1)//p,side="right")]
    i.append(np.full_like(q,p))
    j.append(q)
p,q = np.concatenate(i),np.concatenate(j)
keep = S[p*q]
p,q = p[keep],q[keep]
neq = p!=q
a,b = np.r_[p,q[neq]],np.r_[q,p[neq]]
m = a*b
weights = np.log(b)
blocks = np.floor(np.log2(a/(U+1))).astype(int)
sd = np.sqrt(np.bincount(blocks,weights*weights))
coefs = np.zeros(H)
np.add.at(coefs,m,weights/sd[blocks]/math.sqrt(len(sd)))
adj = coefs - (np.add.reduceat(coefs,starts)/counts).repeat(W)[:H]*S
print("combined iid sd after local centering", np.linalg.norm(adj))
for name,f in (("mu",F),("fake",nu),("random",rnd)):
    pred = np.add.reduceat(f,starts)/counts
    raw = np.bincount(blocks,weights*f[m])/sd
    deb = raw-np.bincount(blocks,weights*pred[m//W])/sd
    print(name,"raw",raw,"debiased",deb,"combined",deb.sum()/math.sqrt(len(sd)),
          "iid-normalized",np.dot(f,adj)/np.linalg.norm(adj))
    for A in (64,300,2000):
        B = (H-1)//(2*A)
        idx = np.arange(A,2*A,dtype=np.int32)[:,None]*np.arange(1,B+1,dtype=np.int32)
        X = f[idx]
        mask = S[idx].astype(float)
        K, n = X@X.T, mask@mask.T
        np.fill_diagonal(K,0)
        ok = np.triu(n>0,1)
        Z = K[ok]/np.sqrt(n[ok])
        print(name,A,B,len(Z),"mean rms maxabs maxrow/AB",Z.mean(),
              np.sqrt(np.mean(Z**2)),np.abs(Z).max(),np.abs(K).sum(1).max()/(A*B))
        del idx,X,mask,K,n
