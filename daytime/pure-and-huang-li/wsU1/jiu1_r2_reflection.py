"""Numerical audit for the reflection argument. Values are ordered.
All reported convolution minima are checked by direct integer enumeration.
"""
import math
import json
import numpy as np
from scipy.fft import rfft, irfft
from jiu1_r2_check import factor_tables

def audit(M):
    prime,omega=factor_tables(M)
    ps=np.flatnonzero(prime).tolist()
    neg=(omega%2).astype(bool)
    pos=np.logical_not(neg)
    pos[0]=False
    sqf=np.ones(M+1,bool)
    for p in ps:
        if p*p>M: break
        sqf[p*p::p*p]=False
    sqf[::2]=False
    R=np.arange(1024,M+1,2)
    data={}
    def levels(mask,tag,norm=1):
        v=rfft(mask,n=2*M)
        est=irfft(v*v,n=2*M)[1024:M+1:2]
        vals=np.rint(est).astype(np.int32)
        err=float(np.max(np.abs(est-vals)))
        assert err<1e-6
        rows=[]
        for lo in range(10,int(math.log2(M))):
            i,j=(2**lo-1024)//2,(2**(lo+1)-1024)//2
            normed=vals[i:j]/R[i:j]
            if norm!=1: normed*=np.log(R[i:j])**2
            k=int(normed.argmin())+i
            n=int(R[k])
            c=int(np.count_nonzero(mask[1:n]&mask[1:n][::-1]))
            assert c==vals[k]
            rows.append(dict(X=2**lo,N=n,count=c,min=float(normed.min()),
                             mean=float(normed.mean())))
        data[tag]=dict(rows=rows,roundoff=err,factor="1" if norm==1 else "log(N)^2")
        return vals
    mm=levels(neg,"odd_Omega")
    pp=levels(pos,"even_Omega")
    sq=levels(neg&sqf,"odd_squarefree_odd_Omega")
    ppair=levels(prime,"primes",2)
    assert (mm>=sq).all() and (sq>=ppair).all()
    ss=(mm+pp)/R
    j=int(ss.argmin())
    n=int(R[j])
    assert np.sum(neg[1:n]==neg[1:n][::-1])==mm[j]+pp[j]
    data["same_sign_min"]=[n,float(ss[j])]
    data["cases"]=[]
    for n in [1024,1155,2310,30030,65536,65537,510510,1000000,1048576,2**21]:
        if n>M: continue
        x=np.arange(n)
        f=(1-2*(omega[:n]%2)).astype(np.int8)
        f[0]=0
        eplus=int(np.sum(f[(-x)%n]!=f[x]))
        eminus=int(np.sum(f[(-x)%n]!=-f[x]))
        assert eplus+eminus==n-1
        e=[0]
        for k in range(1,54):
            ek=int(np.sum(f[(k*x)%n]!=(1-2*(omega[k]%2))*f[x]))
            e.append(ek)
            for a in range(1,k):
                if k%a==0:
                    assert ek<=e[a]+math.gcd(a,n)*e[k//a]
            if prime[k]:
                for E in (eplus,eminus):
                    assert ek<=sum((1+math.gcd(k,n))*e[a]+2*a+(a+a*math.gcd(k,n))*E
                                   for a in range(1,k))
        t=(f[1:]<0)&(f[1:][::-1]<0)
        o=omega[1:n]+omega[1:n][::-1]
        hist=np.bincount(o[t])
        refined=t&sqf[1:n]&sqf[1:n][::-1]
        data['cases'].append(dict(N=n,opposite=eplus,same=eminus,mm=int(t.sum()),
            pp=eminus-int(t.sum()),mm_odd_sqf=int(refined.sum()),errors=e[1:],
            histogram_omega_sum=hist.tolist()))
    # A completely multiplicative real character on units has zero
    # anti-reflection error. The same character detects the twist.
    q=10007
    assert prime[q] and q%4==3
    f=np.array([0]+[1 if pow(i,(q-1)//2,q)==1 else -1 for i in range(1,q)])
    assert np.all(f[1:]==-f[1:][::-1])
    data['odd_character']={'q':q,'same':0,'matched_character_sum':int(f@f)}
    return data
if __name__=="__main__":
    print(json.dumps(audit(2**21),indent=2))


