"""Check round two divisor-row certificates and the signed tail formula.

Python -B ji_gb_r2_dual_checks.py
The dual certificates use exact rational numbers based on log2 weights
rounded down to 1/64. Signed tail magnitudes are floating-point diagnostics.
"""
import math
import itertools
import numpy as np
from ji_gb_r2_checks import tables

LIMIT = 2000000
CENTERS = [65536,262144,1048576,1201200,2000000]


def check_pruning(V,Z,A,prime,mu):
    """Test the algebra of section 3 on all subsets, using small example A.

    The analytic constants use A=100. Small A is for exercising the branching
    logic on a finite problem and does not test the analytic mean estimate.
    """
    W=V*Z**A
    ps=list(map(int,np.flatnonzero(prime[:V+1])))
    lo=[p for p in ps if p<=Z]
    big=[d for d in range(1,V+1) if mu[d] and all(d%p for p in lo)]
    coeff={}
    deleted={}
    for d in big:
        deleted[d]=[]
        def visit(a,stop,j):
            assert a*d<=W and a*d not in coeff
            coeff[a*d]=int(mu[d])*(-1)**j
            for p in lo:
                if p>=stop:
                    break
                if j%2==0 and d*a*p**(A+1)>W:
                    assert d*a*p>V
                    deleted[d].append((a*p,p))
                else:
                    visit(a*p,p,j+1)
        visit(1,Z+1,0)
    extreme=[]
    for mask in itertools.product([0,1],repeat=len(ps)):
        n=math.prod(p for bit,p in zip(mask,ps) if bit)
        val=sum(c for r,c in coeff.items() if n%r==0)
        extreme.append(val)
        exact=int(all(n%p for p in lo))
        expected=0
        for d in big:
            if n%d==0:
                fd=exact+sum(n%a==0 and all(n%q for q in lo if q<p)
                             for a,p in deleted[d])
                expected+=int(mu[d])*fd
        assert val==expected
        if Z==V:
            assert val>=exact
    for n in range(1,V+1):
        assert sum(c for r,c in coeff.items() if n%r==0)==int(n==1)
    print("pruning V,Z,A,W,rows,removed,subsets,min,max",V,Z,A,W,len(coeff),
          sum(map(len,deleted.values())),len(extreme),min(extreme),max(extreme))


def cert(N, V, W, prime, mu, lam):
    """Finite version with integer cutoffs V<W. Every inequality is checked in Z."""
    D = N//V
    ell = lambda j: (int(j)**64).bit_length()-1
    gap = ell(W)-ell(V)
    den = ell(N)*gap
    coef = np.zeros(D+1,dtype=np.int64)
    kval = np.zeros(N+1,dtype=np.int64)
    a = np.flatnonzero(prime[:N])
    b = N-a
    truth = prime[b].astype(np.int64)
    # Small divisors and small prime powers.
    q = np.flatnonzero(lam[:D//W+1])
    for r in range(1,W+1):
        f = int(mu[r])*(max(0,ell(W)-ell(r))-max(0,ell(V)-ell(r)))
        if not f:
            continue
        coef[r] += ell(N)*f
        kval[r::r] += f
        np.add.at(coef, np.lcm(q,r), -lam[q].astype(np.int64)*f)
    assert kval[1] == gap and not np.any(kval[2:V+1])
    # The individual high rows are selected without using P(N-p).
    q = np.flatnonzero(prime[:D+1])
    q = q[q>D//W]
    count = np.zeros_like(q)
    last = np.zeros_like(q)
    for k in range(1,V*W+2):
        ok = k*q<N
        ii = np.flatnonzero(ok)
        hit = ii[prime[N-k*q[ii]]]
        count[hit] += 1
        last[hit] = k
    assert (V*W+2)*(D//W+1) > N
    unique = q[count == 1]
    coef[unique] -= lam[unique].astype(np.int64)*kval[last[count==1]]
    score = np.zeros(N+1,dtype=np.int64)
    for d in np.flatnonzero(coef):
        score[d::d] += coef[d]
    # Independent pointwise reconstruction after the compression.
    part = np.zeros(N+1,dtype=np.int64)
    for d in np.flatnonzero(lam[:D//W+1]):
        part[d::d] += lam[d]
    np.add.at(part,unique*last[count==1],lam[unique])
    assert np.array_equal(score[b],kval[b]*(ell(N)-part[b]))
    # All inputs are small enough for exact accumulation in int64.
    assert int(np.max(np.abs(score)) + den)*N*4 < 2**63
    values = score[b]
    loss = int(abs(values - den*truth).sum())
    comp_positive = int(np.maximum(0,values[truth==0]).sum())
    lb = int(values.sum()) - 2*int(np.maximum(0,values-den*truth).sum())
    R = int(truth.sum())
    assert lb == den*R-loss
    print("dual",N,V,W,D,R,den,lb,loss,comp_positive,
          len(unique),int(count[count>1].sum()),"lb",round(lb/den,4))
    return lb


def tail(N, exponents, mu, Lambda, prime, singular):
    v,w,b0 = exponents
    V,W,B = (N**u for u in (v,w,b0))
    assert 0<v<w<=b0 and w+b0<0.5
    K=np.zeros(N+1)
    for r in range(1,int(W)+1):
        f=(max(math.log(W/r),0)-max(math.log(V/r),0))/math.log(W/V)
        if r<=V:
            f=1.
        K[r::r] += mu[r]*f
    assert K[1]==1 and not np.any(K[2:int(V)+1])
    sh=np.zeros(N+1)
    for q in np.flatnonzero(Lambda[:int(B)+1]):
        sh[q::q]+=Lambda[q]
    n=np.arange(1,N)
    main=float((Lambda[N-n]*K[n]*(np.log(n)-sh[n])).sum())
    # Enumerate k first. All n=k*q are in [1,N-1].
    total=0.
    size=0.
    correction=0.
    low=int(B)+1
    for k in range(int(V)+1,(N-1)//low+1):
        if abs(K[k])<1e-14:
            continue
        top=(N-1)//k+1
        block=Lambda[low:top]*Lambda[N-k*low:0:-k]
        mass=float(block.sum())
        total+=K[k]*mass
        size+=abs(K[k])*mass
    # Account exactly for the large nonprime powers and k=1 with q<=B.
    powers=np.flatnonzero((Lambda[:N]>0) & (~prime[:N]))
    for q in powers[powers>=low]:
        k=np.arange(1,(N-1)//q+1)
        correction+=float((Lambda[q]*Lambda[N-k*q]*(K[k*q]-K[k])).sum())
    correction-=float((Lambda[1:low]*Lambda[N-1:N-low:-1]).sum())
    R=float((Lambda[1:N]*Lambda[N-1:0:-1]).sum())
    assert abs(main-R-total-correction)<1.e-7*N
    print("tail",N,exponents,"V,W,B",round(V,2),round(W,2),round(B,2),
          "A,R,T,absT,corr divided by S*N",
          *(round(t/(N*singular),6) for t in (main,R,total,size,correction)))


def main():
    prime,_,mu,_,_,lam = tables(LIMIT)
    for V,Z,A in [(11,11,2),(15,11,2),(25,5,3),(31,7,2),(31,2,100)]:
        check_pruning(V,Z,A,prime,mu)
    ps=np.flatnonzero(prime)
    Lambda=np.zeros(LIMIT+1)
    Lambda[ps]=np.log(ps)
    for p in map(int,ps[ps<=math.isqrt(LIMIT)]):
        q=p*p
        while q<=LIMIT:
            Lambda[q]=Lambda[p]
            q*=p
    print("dual N V W D R denominator lowerNumerator lossNumerator compPositiveNumerator unique collisionRows")
    for N in CENTERS:
        for V,W in [(2,4),(3,5),(4,7),(6,12),(8,16),(12,24),(16,32)]:
            cert(N,V,W,prime,mu,lam)
        p=ps.astype(float)
        # Euler product truncated at LIMIT for display only.
        singular=float(np.prod(np.where(N%ps==0,1.-1./p,1.-2./p)/(1.-1./p)**2))
        base=2*float(np.prod(1-1/(p[1:]-1)**2))
        expected=base*math.prod((int(q)-1)/(int(q)-2) for q in ps[1:] if N%q==0)
        assert 1.32 < base < 1.321 and math.isclose(singular,expected,rel_tol=1e-12)
        print("truncated singular series",N,singular)
        for exponents in [(0.1,0.2,0.25),(0.15,0.225,0.25),(0.2,0.24,0.24)]:
            tail(N,exponents,mu,Lambda,prime,singular)
    print("Certificate and tail identity checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required.")
    main()
