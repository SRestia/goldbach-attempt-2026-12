# -*- coding: utf-8 -*-
"""Finite checks for identities (46.1)–(46.12), over N=2p with p prime."""
import numpy as np
from itertools import product
from math import gcd,isqrt

def prime(n):
    return n>1 and all(n%d for d in range(2,isqrt(n)+1))

def chars(p):
    assert prime(p) and p>2
    g=next(a for a in range(2,p) if len({pow(a,j,p) for j in range(p-1)})==p-1)
    logs=np.zeros(p,dtype=int)
    for j in range(p-1):
        logs[pow(g,j,p)]=j
    result=np.exp((2j*np.pi/(p-1))*np.outer(np.arange(p-1),logs))
    result[:,0]=0
    return result

def run(p,X,Y,q):
    N=2*p
    m=[r for r in range(X,2*X) if prime(r) and N%r]
    a=[r for r in range(Y,2*Y) if prime(r) and N%r]
    assert q>4*Y and q not in m and N%q and len(a)>1
    rng=np.random.default_rng(p+q)
    f=np.zeros(N//X+1,dtype=complex)
    s=[u for u in range(1,len(f)) if gcd(u,N)==1]
    f[s]=rng.integers(-4,5,len(s))+1j*rng.integers(-3,4,len(s))
    f[s]-=np.mean(f[s])
    c=np.zeros(2*N,dtype=complex)
    for mm in m:
        c[mm*np.array(s)] += f[s]
    h=np.arange(-N//Y-2,N//Y+2)
    c_h=np.zeros((len(a),len(h)),dtype=complex)
    for j,b in enumerate(a):
        n=N-b*h
        ok=(n>0)&(n<2*N)
        c_h[j,ok]=c[n[ok]]
    K2=np.sum(np.abs(c_h.sum(axis=0))**2)
    diagonal=np.sum(np.abs(c_h)**2)
    chi=chars(p)
    psi=chars(q)
    t=np.arange(q)
    G=np.zeros((p-1,q),dtype=complex)
    for n in np.nonzero(c)[0]:
        G[:,n%q]+=c[n]*chi[:,n%p]
    assert abs(np.sum(abs(G)**2)/(p-1)-np.sum(abs(c)**2))<1e-7

    def theta(V):
        AJC=sum(chi[:,b%p,None].conj()*V[:,(N-b*t)%q] for b in a)
        return np.sum(abs(AJC)**2,axis=1)-len(a)*np.sum(abs(V)**2,axis=1)
    raw=np.mean(theta(G))
    exact_error=abs(raw+diagonal-K2)
    assert exact_error<1e-7
    V=G.copy()
    V[:,0]=0
    V[:,1:]-=np.mean(V[:,1:],axis=1)[:,None]
    C=G@psi[1:].T
    Xm=sum(chi[:,b%p,None]*psi[None,1:,b%q] for b in m)
    Fs=sum(chi[:,u%p,None]*psi[None,1:,u%q]*f[u] for u in s)
    assert np.max(abs(C-Xm*Fs))<1e-7
    J=psi[1:].conj()@psi[1:,(1-t)%q].T
    VJ=(C*psi[None,1:,N%q].conj())@J/(q-1)
    VP=V[:,(N-t)%q]@psi[1:].T
    assert np.max(abs(VJ*psi[None,1:,N%q]-VP))<1e-7
    Jdiag=np.diag(J)
    assert np.max(abs(Jdiag+psi[1:,-1]))<1e-7

    C0=C*psi[None,1:,N%q].conj()
    jac=np.zeros(p-1,dtype=complex)
    same=np.zeros(p-1,dtype=complex)
    for aa,bb in product(a,a):
        if aa==bb: continue
        left=(bb-aa)*pow(bb,-1,q)%q
        right=(aa-bb)*pow(aa,-1,q)%q
        u=C0*psi[None,1:,left].conj()
        v=C0.conj()*psi[None,1:,right]
        weight=chi[:,bb%p]*chi[:,aa%p].conj()
        jac+=weight*np.sum((u@J)*v,axis=1)/(q-1)**2
        same+=weight*np.sum(u*Jdiag*v,axis=1)/(q-1)**2
    Ya=sum(chi[:,b%p,None]*psi[None,1:,b%q] for b in a)
    assert np.max(abs(same-np.sum((len(a)-abs(Ya)**2)*abs(C)**2,axis=1)/(q-1)**2))<1e-7
    jac_error=np.max(abs(jac-theta(V)))
    assert jac_error<1e-7
    print("N=%d X=%d Y=%d q=%d |Kf|2=%.6f D=%.6f exact_err=%.3g Jac_max_err=%.3g" %
          (N,X,Y,q,K2,diagonal,exact_error,jac_error))

if __name__=="__main__":
    for args in ((101,4,4,19),(257,7,4,23),(257,5,7,41),(509,10,10,47),
                 (521,11,7,31),(1031,17,12,53)):
        run(*args)
