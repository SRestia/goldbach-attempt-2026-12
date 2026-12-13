from survey import *
import mpmath as mp
mp.mp.dps=54
def factors(n):
    p=2;res=[]
    while n>1:
        if p*p>n:p=n
        if n%p==0:res.append(p);n//=p
        else:p+=1
    return res
def independent(a,n):
    # sieve indicators for the coprimality conditions independently
    mask=np.ones(n//2,np.bool_)
    mask[0]=mask[-1]=False
    for p in set(factors(n)+[3,5,7,11,13])-{2}:
        mask[p//2::p]=False
        mask[((n-p)//2)%p::p]=False
    m=np.flatnonzero(mask)*2+1
    assert np.all(m+m[::-1]==n)
    v=(a[m]&31)-1
    l=int(v.max())+1
    tab=np.bincount(l*v+v[::-1],minlength=l*l).reshape(l,l)
    return tab,v,m
def mixed(tab,n):
    s=list(map(int,tab.sum(1)));M=sum(s)
    b=mp.mpf(sum(i*x for i,x in enumerate(s)))/M
    K=ceil(50*log(log(n)))
    e=[mp.exp(-2*b)]
    for k in range(1,K+1):e.append(e[-1]*(-2*b)/k)
    raw=[0,0]; ref=[0,0]
    for k in range(2,2*len(s)-1):
        A=B=0
        for i in range(1,len(s)):
            for j in range(1,len(s)):
                t=sum(comb(i,l)*comb(j,k-l) for l in range(1,k))
                A+=t*int(tab[i,j])*M;B+=t*s[i]*s[j]
        raw.append(mp.mpf(A)/s[0]**2);ref.append(mp.mpf(B)/s[0]**2)
    def coeff(w):
        return [float(mp.mpf(1.25)**k*sum(e[k-i]*w[i] for i in range(min(k+1,len(w))))) for k in range(K+1)]
    return np.array(coeff(raw)),np.array(coeff(ref))
def controls(n,a,out,coeffs):
    tab,v,m=independent(a,n)
    h=collect(n,a,True)
    assert np.array_equal(tab,trim(h[0]))
    true,c=k22(tab,n);g1,g2=mixed(tab,n)
    assert max(abs(c-g1+g2))<1e-11
    for k in range(2,len(c)):coeffs.writerow([n,k,g1[k],g2[k],c[k],np.linalg.norm(c[2:k+1])/(15/32)])
    for i in (2,3):
        ht=trim(h[i])
        assert abs(energy(ht,n,i==3)[0]-energy(ht,n,i==3,1024)[0])<1.e-9
    rng=np.random.default_rng(n)
    u=rng.integers(0,2,len(v),dtype=np.int8)
    iid=np.where(v==0,2*u,1)
    both=(v==0)&(v[::-1]==0)
    left=both&(m<n-m)
    u[left[::-1]]=1-u[left][::-1]
    w=np.where(v==0,2*u,1)
    L=len(tab)
    ix=L*v+v[::-1]
    row=[n,true]
    for g in (w*w[::-1],iid*iid[::-1],2*(v%2),2*((v+v[::-1])%2),~both,1+both):
        t=np.bincount(ix,weights=g,minlength=L*L).reshape(L,L)
        row.append(k22(tab,n,t)[0])
    # bounded switch of composite layers 1,2,3
    if L>=4:
        d=np.zeros(L,dtype=int);d[1:4]=[1,-2,1]
        mat=np.outer(d,d)
        amp=min(tab[mat!=0]/abs(mat[mat!=0]))*.5
        assert (mat@np.arange(L)==0).all() and (mat.sum(1)==0).all()
        row.extend([amp,max(k22(tab,n,tab+sign*amp*mat)[0] for sign in (-1,1))])
    out.writerow(row)
    print(n,factors(n),row,'cc',tab[1:,1:].sum(),flush=True)
if __name__=='__main__':
    a=sieve(100000000)
    with open('controls.csv','w',newline='') as fp,open('coefficients.csv','w',newline='') as gp:
        out=csv.writer(fp);out.writerow('n true U iid Selberg reflection V0 V2 amp switch'.split())
        co=csv.writer(gp);co.writerow('n k joint_cc marginal_product weighted_c cumulative_budget_ratio'.split())
        for n in (1108,2672,3358,4022,10006,30030,510510,1021020,9699690,11741730,17867850,84976406,100000000):
            controls(n,a,out,co)
    with open('near.csv','w',newline='') as fp:
        w=csv.writer(fp);w.writerow('n M primes R K22 k2 k3 k4 tail5'.split())
        for base in (17867850,84976406,9699690,510510,99999900):
            for n in range(base-100,base+101,2):
                h=trim(collect(n,a,False)[0])
                v,c=k22(h,n)
                w.writerow([n,h.sum(),h[0].sum(),h[0,0],v,*c[2:5],np.linalg.norm(c[5:])])
