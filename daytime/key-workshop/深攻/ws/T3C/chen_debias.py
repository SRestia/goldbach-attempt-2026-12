"""Is the small negative drift of X(A) for true mu just the Type-I-visible mean of mu*1_rough (finite-u Buchstab effect)?
Compare X(A) with the prediction  meanF * sum w |F|  where meanF = average of mu(r) over rough squarefree r in (N/2,N),
computed locally (same r-window as the block) to absorb slow variation.
Usage: python -I chen_debias.py N
"""
import sys, math
import numpy as np

N = int(sys.argv[1])
L = math.log(N); z = math.exp(0.35 * L ** 0.8); U = int(round(N ** (1 / 3))); H = N // 2
spf = np.zeros(N + 1, dtype=np.int32)
for p in range(2, int(N ** 0.5) + 1):
    if spf[p] == 0:
        idx = np.arange(p * p, N + 1, p); sel = spf[idx] == 0; spf[idx[sel]] = p
isprime = (spf == 0); isprime[:2] = False
spf[isprime] = np.arange(N + 1, dtype=np.int32)[isprime]
mu = np.ones(N + 1, dtype=np.int8); mu[0] = 0
for p in np.nonzero(isprime)[0]:
    mu[p::p] *= -1
    if p * p <= N: mu[p * p::p * p] = 0
m = np.arange(H); r = N - m
R = (spf[r] > z) & (r > 1)
F = np.where(R, mu[r], 0).astype(np.float64); F[0] = 0
S = (F != 0).astype(np.float64)
# local mean of F over m-windows (on the support), window = 2^16
W = 1 << 16
nb = (H + W - 1) // W
locmean = np.zeros(H)
for i in range(nb):
    sl = slice(i * W, min(H, (i + 1) * W))
    s = S[sl].sum()
    locmean[sl] = F[sl].sum() / s if s else 0.0
print(f"N={N} u=L/log z={L/math.log(z):.2f} global mean of mu on rough sqfree r: {F.sum()/S.sum():+.5f}")
plist = np.nonzero(isprime[:H])[0]
A = U + 1; Z = []
while A < H // (U + 1):
    X = 0.0; P = 0.0; ss = 0.0
    for p1 in plist[(plist >= A) & (plist < 2 * A)]:
        p2 = plist[(plist > U) & (plist * p1 < H)]
        if len(p2) == 0: continue
        idx = p1 * p2; w = np.log(p2)
        X += float(np.dot(w, F[idx])); P += float(np.dot(w, locmean[idx] * S[idx])); ss += float(np.dot(w * w, S[idx]))
    sd = math.sqrt(ss)
    Z.append((X - P) / sd)
    print(f"A={A:8d} raw z={X/sd:+6.2f}  predicted-from-mean z={P/sd:+6.2f}  debiased z={(X-P)/sd:+6.2f}")
    A *= 2
print(f"combined debiased z = {sum(Z)/math.sqrt(len(Z)):+.2f}")
