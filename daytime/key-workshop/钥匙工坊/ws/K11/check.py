"""K11. Run with D:/anaconda/python.exe -B check.py."""
import os
for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[name] = "1"

from math import gcd, isqrt
from itertools import permutations
from fractions import Fraction
import numpy as np


def ramanujan_model(n):
    z = int(round(n ** (1/3)))
    while z**3 > n:
        z -= 1
    while (z+1)**3 <= n:
        z += 1
    mu = [1]*(z+1)
    phi = list(range(z+1))
    for p in range(2, z+1):
        if phi[p] == p:
            for j in range(p, z+1, p):
                phi[j] -= phi[j]//p
                mu[j] *= -1
            for j in range(p*p, z+1, p*p):
                mu[j] = 0
    # Expand c_r(y) = sum_{d|gcd(r,y)} d mu(r/d).
    b = [Fraction(0)]*(z+1)
    for r in range(1, z+1):
        for d in range(1, r+1):
            if r % d == 0:
                b[d] += Fraction(d*mu[r]*mu[r//d], phi[r])
    for d in range(1, z+1):
        avg = sum(b[j]*Fraction(gcd(j, d), j) for j in range(1, z+1)
                  if n % gcd(j, d) == 0)
        assert avg == (Fraction(d, phi[d]) if gcd(n, d) == 1 else 0)
    R = np.zeros(n+1)
    for j in range(1, z+1):
        if b[j]:
            R[j::j] += float(b[j])
    return R, z


def box(A, signs):
    D = len(A)
    gram = A @ A.T
    total = (gram**2).sum()
    sq = A*A
    repeat = (sq.sum(1)**2).sum() + (sq.sum(0)**2).sum() - (sq**2).sum()
    if D == 64:
        direct = sum((row.sum()**2 - (row**2).sum())
                     for i in range(D) for j in range(D) if i != j
                     for row in [A[i]*A[j]])
        assert np.isclose(total-repeat, direct)
    return total/D**4, (total-repeat)/D**4, (signs @ A @ signs)/D**2


def check(D):
    n = 5*D*D
    prime = np.ones(n+1, dtype=bool)
    prime[:2] = False
    for p in range(2, int(n**0.5)+1):
        if prime[p]:
            prime[p*p::p] = False
    R, z = ramanujan_model(n)
    u = np.arange(D, 2*D, dtype=np.int64)
    signs = np.ones(2*D, dtype=np.int8)
    for p in np.flatnonzero(prime[:2*D]):
        t = int(p)
        while t < 2*D:
            signs[t::t] *= -1
            t *= int(p)
    s = signs[u].astype(float)
    y = n - u[:,None]*u
    w = np.log(y)*prime[y]
    A = w - R[y]
    B = A + w*s[:,None]*s
    real = box(A, s)
    fake = box(B, s)
    assert np.isclose(fake[2]-real[2], w.mean())
    print(D, n, z, *(f"{v:.8f}" for v in (*real, *fake, w.mean())))
    return real[1], fake[1]


def distinct_four(B):
    # Mobius inversion on the partitions of four labelled positions.
    F = B.sum(0)
    norm = lambda a: (a*a).sum()
    inner = lambda a, b: (a*b).sum()
    tr = lambda a, b, c, d: inner(a @ b.T, d @ c.T)
    full = norm(F @ F.T)
    left = B @ B.transpose(0, 2, 1)
    right = B.transpose(0, 2, 1) @ B
    U, V = left.sum(0), right.sum(0)
    W = B @ F.T
    one_pair = 2*(inner(U, F @ F.T) + inner(V, F.T @ F) + inner(W, W.transpose(0, 2, 1)))
    flat = B.reshape(len(B), -1)
    C = (flat.T @ flat).reshape(F.shape*2)
    two_pairs = norm(U) + norm(V) + inner(C, C.transpose(0,3,2,1))
    mixed = full - one_pair + two_pairs + 8*inner(left, W) - 6*norm(left)
    if len(B) <= 8:
        assert np.isclose(mixed, sum(tr(*t) for t in permutations(B, 4)))
    return full/F.size**2, mixed/F.size**2


def geometry(D):
    n = 5*D**2
    p = 4*n+1
    while any(p % j == 0 for j in range(2, isqrt(p)+1)):
        p += 2
    y = np.arange(p)
    a = y[1:]
    inv = np.array([pow(j, -1, p) for j in range(1, p)])
    phase = np.zeros(p, dtype=complex)
    phase[inv] = np.exp(2j*np.pi*a/p)
    K = np.fft.ifft(phase).real*np.sqrt(p)
    u = np.arange(D, 2*D)
    prod = n - u[:,None]*u
    R, _ = ramanujan_model(n)
    prime = np.ones(n+1, dtype=bool)
    prime[:2] = False
    for j in range(2, isqrt(n)+1):
        if prime[j]:
            prime[j*j::j] = False
    f = np.zeros(p)
    I = y[D**2:4*D**2+1]
    f[I] = prime[I]*np.log(I)-R[I]
    chi = -np.ones(p)
    chi[0] = 0
    chi[a*a % p] = 1
    for kind, h in [('prime', f), ('rank1', chi[(n-y) % p])]:
        # Center on the nonzero residues, so the t=0 coefficient vanishes.
        g = h.copy()
        g[0] = 0
        g[1:] -= g[1:].mean()
        tmp = np.zeros(p, dtype=complex)
        tmp[inv] = np.fft.ifft(g)[1:]
        c = np.fft.ifft(tmp).real*np.sqrt(p)
        if kind == 'rank1':
            assert np.max(np.abs(c)) <= (2+1/(p-1)+1e-9)/np.sqrt(p)
        B = K[a[:,None,None]*prod % p]
        B *= c[1:,None,None]
        assert np.max(np.abs(B.sum(0)-g[prod])) < 1e-10
        assert np.isclose(c @ c, g @ g / p)
        if D == 8:
            distinct_four(B[:7])
        full, mix = distinct_four(B)
        print(kind, D, p, f"{full:.9f}", f"{mix:.9f}")
        del B


if __name__ == "__main__":
    print("D N Z full off lambda full_fake off_fake lambda_fake mean_w")
    data = [check(2**i) for i in range(6, 11)]
    print("pass:", all(abs(a) < .02 and b > .025 for a, b in data[-2:]))
    print("model D p full distinct")
    for D in (8, 16, 32):
        geometry(D)
