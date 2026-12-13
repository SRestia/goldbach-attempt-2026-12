from audit import *
def case(n):
    W=weights(n)
    e,d=table(n,W['U'])
    x=iv.mpf('0.05')/iv.log(iv.log(n))
    c2=sum(Fraction(c*prod(w for k,w in s),prod(k for k,w in s)) for (s,h),c in d.items() if len(s)==2)
    print('U',n,'c2',c2,'negative argument',evaltab(d,x)[-1])
    if n==10160:assert evaltab(d,x)[-1]>0
    for m in range(2,n-1):
        if len(fac[m])==len(fac[n-m])==1 and all(W['U'][p] for p in fac[m]|fac[n-m]):
            print('example',m,n-m,fac[m],fac[n-m]);break
def direct(n):
    x=iv.mpf('.2')/iv.log(iv.log(n))
    B=2*iv.mpf('0.660161815846869573927812110014')*n/iv.log(n)**2
    for p in fac[n]:
        if p>2:B*=(p-1)/iv.mpf(p-2)
    S=B*x*x
    z=cut(n,1,3)
    t=evaltab(table(n,weights(n)['true'])[1],x)
    G=gram(n,weights(n),1,3)
    r=dict(n=n,z=z,PP=G['PP'],SS=G['SS'],X2=G['bias'],X1p=val(t[1]/S),X1m=val(t[-1]/S))
    wide=Counter();rough=Counter();ssout=ssin=five=0
    for m in range(3,n//2,2):
        b=n-m
        if gcd(m,n)>1 or not sf[m] or not sf[b]:continue
        i,j=sorted([om[m],om[b]])
        if (i,j)==(2,3):five+=1
        if (i,j)!=(2,2):continue
        p,q=spf[m],spf[b]
        if max(p,q)**4<=n and min(m//p,b//q)**3>n:wide[p,q]+=1
        if min(p,q)>=z:
            ssin+=2
            rough[p,q]+=1
        else:ssout+=2
    K=sum(2*(b//2) for b in wide.values())
    H=sum(2*(b//2) for b in rough.values())
    r.update(K=K,H=H,wide_down=val(K*x*x/(2*B)),rough_down=val(H*x*x/(2*B)),X2wide=G['bias'],X2rough=G['bias']-H//2)
    # Common multiplier 16 (rough SS) or 512 (layer five) on the first
    # edge in each complete block. The others in those blocks get zero.
    k=16
    h=512
    r.update(five=five,active5=five//h,ssin=ssin,ssout=ssout,activeSS=ssin//(2*k))
    inc5=2*(h*h-h)*(five//h)
    incSS=2*(k*k-k)*(ssin//(2*k))
    r.update(X1m5=val((t[-1]-inc5*x**5)/S),X2ss=G['bias']-incSS)
    # same (2,2) transfer using uniform joint weights. No changes at prime edges.
    D=min(ssout,5*ssin)
    r.update(D=D,X2transfer=G['bias']-D,X1transfer=val(t[-1]/S))
    print(r);return r
def grouped():
    n=2**24
    # odd numbers only. p[i] is smallest prime of 2i+1
    p=np.zeros(n//2,dtype=np.int32)
    for q in P[1:]:
        if q*q>n:break
        v=p[q*q//2::q]
        v[v==0]=q
    m=np.arange(3,n//2,2,dtype=np.int32)
    a=m.copy();b=n-m
    ok=np.ones(len(m),bool)
    def step(v):
        u=p[v//2]
        u=np.where(u==0,v,u)
        v//=u
        ok[:]&=(u==1)|(v%u!=0)
        return u
    pref=np.zeros(len(m),np.int64)
    out=[]
    x=iv.mpf('.2')/iv.log(iv.log(n))
    B=2*iv.mpf('0.660161815846869573927812110014')*n/iv.log(n)**2
    for k in range(3):
        if k:
            d=step(a);e=step(b)
            ok[:]&=(d>1)&(e>1)&(d<=31)&(e<=31)
            pref=pref*1024+d*32+e
        good=ok.copy()
        def layers(v):
            v=v.copy()
            o=np.zeros(len(v),np.int8)
            for i in range(4):
                u=p[v//2];u=np.where(u==0,v,u)
                v//=u
                good[:]&=(u==1)|(v%u!=0)
                o+=(u!=1)
            good[:]&=(v==1)&(o>=2)
            return o-2
        i=layers(a);j=layers(b)
        A,c=np.unique(pref[good]*9+3*i[good]+j[good],return_counts=True)
        groups=defaultdict(lambda:np.zeros((3,3),np.int64))
        for h,t in zip(A,c):groups[h//9][h%9//3,h%3]=t
        v=np.array([1,-2,1],np.int64);V=np.outer(v,v)
        assert np.all(V@np.array([1,1,1])==0) and np.all(V@np.arange(3)==0)
        dsum=0;live=0
        for key,T in groups.items():
            d=int((4*T//abs(V)).min())
            if not d:continue
            live+=1;dsum+=d
            assert np.all(8*T-d*V>=4*T) and np.all(8*T+d*V>=4*T)
        out.append(dict(n=n,k=k,groups=len(groups),live=live,sum8b=dsum,delta_plus=val(dsum*x**(2*k+2)*(1-x)**4/(4*B)),delta_minus=val(dsum*x**(2*k+2)*(1+x)**4/(4*B))))
        print(out[-1])
    return out
if __name__=='__main__':
    for c in (.3,.7):
        x=1-c/log(log(N))**.5
        v=np.array([prod(prod((j+x)/(j+1) for j in range(e)) for e in fac[m].values()) for m in range(1,N)])
        print('projection',c,v.mean()**2/(v**2).mean())
    for n in (10160,10000,50000,100000):case(n)
    save('shadows',[direct(n) for n in (10000,50000,65536,100000)])
    save('prefix',grouped())
