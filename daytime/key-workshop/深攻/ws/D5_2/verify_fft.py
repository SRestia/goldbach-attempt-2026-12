"""Independent direct character calculation at 2**20, without residue bins."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import csv
import math
import numpy as np

N = 2**20
S = 1.3203236316937392
L = np.log(N)
with open("s2.csv",encoding="utf-8") as file:
    data = {x["model"]:x for x in csv.DictReader(file) if int(x["N"]) == N}
h = N//4
p5 = np.fromiter((pow(5,j,N) for j in range(h)),dtype=np.int64)
freq = np.arange(h)
use = (freq%(h//512)!=0)  # q=2048, ord_q(5)=512
b = np.ones(N,bool)
om = np.zeros(N,int)
mu = np.ones(N,int)
z = np.exp(np.sqrt(L))
inv = 1.
rough = np.ones(N,bool)
A = np.full((2,N),L)/np.array([.25,.79])[:,None]
for p in range(2,N):
    if not b[p]:
        continue
    b[p*p::p] = False
    mu[p::p] *= -1
    mu[p*p::p*p] = 0
    if p<=z:
        inv *= p/(p-1)
        rough[p::p] = False
    t = p
    while t<N:
        om[t::t] += 1
        t *= p
    for j,u in enumerate((.25,.79)):
        A[j,p::p] *= -math.expm1(-u*math.log(p)/L)
A[:,[1,-1]] = 0
mask = np.arange(N)<N//2
ha = 2*rough*mask*inv*(1+np.roll((mu*rough)[::-1],1))
ha[[1,-1]] = 0

def fft(x):
    return np.fft.fft(x[p5]+x[-p5]),np.fft.fft(x[p5]-x[-p5])

for name in ("true","lambda","HA2","HA2_full"):
    for j,u in enumerate(("a","d")):
        F = A[j].copy()
        if name=="lambda":
            F *= 1+(-1)**om
        if name.startswith("HA2"):
            F = ha
        G = A[j]*(~mask) if name=="HA2" else A[j] if name=="HA2_full" else F
        e,o = fft(F)
        g,t = fft(G)
        H = np.sum((e*g.conj()-o*t.conj())[use]).real/(N*S*(2*h))
        error = abs(H-float(data[name]["H_"+u]))
        print(name,u,H,error)
        assert error<1e-10
