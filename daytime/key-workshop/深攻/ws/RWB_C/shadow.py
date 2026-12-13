from scan04 import actual,put
from scan03 import four,levels,rules,src,np,math,njit
@njit
def evaluate(big,rest,vec):
    f=np.ones(len(rest),np.complex128)
    for i in range(2,len(f)):
        f[i]=f[rest[i]]*vec[big[i]]
    return f

def rearrange(n,big,rest,pr,power):
    x=np.arange(2,n-1)
    p=rest[x]
    ok=(pr[p] & (p*big[x].astype('int64')==x) & (p>n**power) & (n%p.clip(1)!=0) & (n%big[x]!=0))
    x=x[ok&ok[::-1]]
    assert len(x)%2==0
    # Similar p and q, then repair pairs sharing a divisor.
    p=rest[x]
    rank=np.lexsort((big[x],np.floor(np.log2(p.astype(float))*5)))
    u=x[rank].reshape(-1,2).copy()
    bad=np.flatnonzero(np.gcd(u[:,0],u[:,1])>1)
    rng=np.random.default_rng(n)
    for i in bad:
        a,b=u[i]
        if math.gcd(a,b)==1:continue
        for radius in [16,128,4096,len(u)]:
            k=rng.integers(max(i-radius,0),min(len(u),i+radius+1),64)
            good=(np.gcd(a,u[k,1])==1)&(np.gcd(b,u[k,0])==1)&(k!=i)
            if good.any():
                j=k[good][0]
                u[i,1],u[j,1]=u[j,1],u[i,1]
                break
        else: raise ValueError(i)
    assert (np.gcd(u[:,0],u[:,1])==1).all() and np.array_equal(np.sort(u.ravel()),x)
    return u.ravel(),u[:,::-1].flatten()
@njit
def change(n,J,mu,pos,v,lg,x,y):
    out=np.zeros((2,J+1))
    for i in range(len(x)):
        z=x[i]
        for j in range(pos[z],pos[z+1]):
            b=v[j]
            for sign in (-1,1):
                w=n-z if sign<0 else y[i]
                for k in range(pos[w],pos[w+1]):
                    c=v[k]
                    put(out,lg[b]+lg[c],mu[b]*mu[c]*sign)
    return out[0]
@njit
def lost(n,J,mu,pos,v,lg,x):
    out=np.zeros((2,J+1))
    for z in x:
        for j in range(pos[z],pos[z+1]):
            b=v[j]
            for k in range(pos[n-z],pos[n-z+1]):
                c=v[k]
                put(out,lg[b]+lg[c],mu[b]*mu[c])
    return out[0]
def test(n,s,w,bases):
    mu,pr,lam=four['sieve'](n)
    primes=np.flatnonzero(pr)
    big,rest=levels(n,primes)
    pp=np.flatnonzero(pr&pr[::-1])
    perms=[rearrange(n,big,rest,pr,c) for c in [.30,.25]]
    print('N, pp, RR30, RR25',n,len(pp),*[len(x) for x,y in perms],flush=True)
    vec=np.ones(n+1,complex)
    vals=[]
    low=src['low_coefficients'](n)
    for z,base in zip(s,bases):
        vec[primes]=1-primes.astype(float)**(-z)
        f=evaluate(big,rest,vec)
        A=f[2:-2]@f[-3:1:-1]
        e=A-(n-3)*src['local'](n,z,base)-low@np.arange(1,len(low)+1,dtype=float)**(-z)
        vals.append([e,e-f[pp]@f[n-pp]]+[e+f[x]@(f[y]-f[n-x]) for x,y in perms])
    print('03 true V RR30 RR25',np.sqrt(w@abs(np.array(vals))**2)/n**.65,flush=True)
    del f,vec,rest,big
    J=(n**4).bit_length()+2
    lg=np.log2(np.arange(n+1).clip(1))
    pos,v=four['divisor_list'](mu)
    a=actual(n,mu,pos,v,lg)[:J+1]
    b,err,K=four['reference'](n,J,mu,n*n,pr,lg,4096)
    d=lost(n,J,mu,pos,v,lg,pp)
    x,y=perms[0]
    delta=change(n,J,mu,pos,v,lg,x,y)
    P=np.cumsum([a-b,(a-d)*((n-3)/(n-3-len(pp)))-b,a+delta-b],axis=1)
    G=lam[2:-2]@lam[-3:1:-1]
    rec=K*lam.sum()**2/(n-3)-math.log(2)**2*(P@np.arange(J+1))
    rec-=K*(lam.sum()**2-lam[2:-2].sum()**2)/(n-3)
    assert max(abs(rec[[0,2]]-G))<.002
    start=int(.6*lg[n])+1
    assert max(abs(delta[:start]))<1e-7
    j=abs(P[:,start:J]).argmax(1)+start
    peak=abs(P[np.arange(3),j])/K
    print('04 true V RR30',peak/n**.8,'H',peak*math.log(n)**2/n/.08,'at',j,'errH',err/K*math.log(n)**2/n/.08,flush=True)
if __name__=='__main__':
    import sys
    grids={}
    for n in map(int,sys.argv[1:]):
        nodes=max(128,2*math.ceil(4*math.log(n)))
        if nodes not in grids: grids[nodes]=rules(nodes)
        print('Gauss nodes',nodes,flush=True)
        test(n,*grids[nodes])
