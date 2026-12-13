"""Run from this directory with D:/anaconda/python.exe -B certify.py."""
import os
os.environ['OMP_NUM_THREADS']='1'
import math, csv
from fractions import Fraction as F
from collections import Counter
import numpy as np

def logbounds(x):
    assert 1 <= x <= 4
    t=(x-1)/(x+1)
    s=sum(2*t**(2*i+1)/(2*i+1) for i in range(28))
    return s,s+2*t**57/(57*(1-t*t))

def bounds(u,n):
    th=F(499,1000)
    b=2/th
    a=b*logbounds(u*th-1)[0]
    step=(F(1,3)-1/u)/n
    lo=hi=0
    # Use integer directed rounding and an upper bound 4*(3/5)^65 on log tail.
    D=10**13
    for i in range(n+1):
        x=1/u+i*step
        t=(1-3*x)/(1-x)
        assert 0<=t<=F(3,5)
        z=int(t*D)
        p=z
        s=0
        for j in range(1,65,2):
            s+=2*p//j
            p=p*z//D*z//D
        # p_j differs from D*t^j by at most 2*j units, plus 1 per term.
        assert 4*F(3,5)**65*D<20
        if i: lo+=int(s/(x*(1-x)))
        if i<n: hi+=math.ceil((s+6000)/(x*(1-x)))
    c5=u*(u-5)**4/2880
    return a,b,step*lo/D,step*hi/D+c5

def dual():
    for i in [50,53,54,55,56,57,58,59]:
        u=F(i,10)
        a,b,c,d=bounds(u,16384)
        print('u, a, b, c3lo, c_hi, margin_lo',*(round(float(x),9) for x in (u,a,b,c,d,a-b*d)))
        if i==55:
            assert a>F(223,100) and b<F(4009,1000) and c>F(544,1000) and d<F(545,1000)
            assert b*d<F(2185,1000)
    # Rational coarse relaxation: rows P,O,Q. Z = A-D-2G+2OO.
    for cut in [False,True]:
        A,D=F(223,100),F(2185,1000)
        G=(A-D-F(1,50))/2 if cut else F(0)
        Q=F(19,2)-A-D
        M=[[G,0,A-G],[0,0,D],[A-G,D,Q-A+G-D]]
        assert min(map(min,M))>=0 and list(map(sum,M))==[A,D,Q]
        assert F(223,100)<=A<=F(401,100) and 0<=D<=F(2185,1000) and sum(map(sum,M))<=17
        Z=A-D-2*G+2*M[1][1]
        assert not cut or Z<=F(1,50)
        assert G==(F(1,80) if cut else 0)
        print('coarse optimum',G,'table',[[str(x) for x in row] for row in M])

def roof(N,a,b):
    lo,hi=0,N+1
    while hi-lo>1:
        x=(lo+hi)//2
        if x**b<N**a: lo=x
        else: hi=x
    return hi

def labels(N):
    sm=np.arange(N,dtype=np.int32)
    for p in range(2,math.isqrt(N-1)+1):
        if sm[p]==p:
            w=sm[p*p::p]
            np.minimum(w,p,out=w)
    om=np.zeros(N,np.int8)
    k=om.copy()
    sf=np.ones(N,np.int8)
    a,b=roof(N,1,8),roof(N,1,3)
    l=2
    while l<N:
        ss=slice(l,min(2*l,N))
        p=sm[ss]
        v=np.arange(l,min(2*l,N),dtype=np.int32)//p
        om[ss]=1+om[v]
        k[ss]=k[v]+((p>=a)&(p<b))
        sf[ss]=sf[v]*(p!=sm[v])
        l*=2
    lam=1-2*(om%2)
    P=(om==1).astype(np.int8)
    R=(sm>=roof(N,2,11)).astype(np.int8)
    O=R*(om>=3)*(om%2)
    W=(sm>=a)*(2-k)
    J=((sm>=a)&(om==3)&(k==1)).astype(np.int8)
    V=(sm>=roof(N,1,6)).astype(np.int8)
    U=(sm>=a)*(om%2)*np.maximum(k-2,0)
    s=roof(N,7,8)
    assert np.array_equal(((1-lam)*W)[s:],(4*P+2*J-2*U)[s:])
    assert np.array_equal(((1-lam)*R)[s:],(2*(P+O))[s:])
    return sm,om,k,lam,lam*sf,P,R,O,W,J,V,U

def vs_intervals(N,sm,mu,z):
    # r>N/2, h=1/16, arbitrary 0<=rho<=1 on transition.
    # all f bracketed in units of 1/128 by integer powers.
    H=N//2
    mat={}
    for d in range(1,roof(N,7,16)):
        if mu[d]==0 or (d>1 and sm[d]<=z): continue
        a=next(i for i in range(129) if N**i>=d**128)
        b=next(i for i in range(129) if H**i>=d**128)
        low=max(0,64-b) if b<=48 else 0
        high=0 if a>=57 else min(64,65-a)
        j=d.bit_length()-1
        if j not in mat: mat[j]=np.zeros((2,H),np.int32)
        r=np.arange(((H+1+d-1)//d)*d,N,d)
        r=r[sm[r]>z]
        s=mu[r].astype(np.int32)*int(mu[d])
        mat[j][0,N-r]+=np.minimum(s*low,s*high)
        mat[j][1,N-r]+=np.maximum(s*low,s*high)
    return mat

def once(n,detail=False):
    N=2**n
    sm,om,k,l,mu,P,R,O,W,J,V,U=labels(N)
    H=N//2
    start=roof(N,7,8)
    if start**8==N**7: start+=1
    I=np.arange(start,H,dtype=np.int32)
    # H is composite and even, excluded in this finite discretization.
    keep=(sm[I]>=4)&(sm[N-I]>=4)
    bins=np.array_split(I[keep],4)
    mov=[]
    def centered(x):
        a=int(l[x].sum())
        mark=(l[x]==(1 if a>0 else -1))&(P[x]==0)
        b=int(mark.sum())
        assert b>abs(a)
        v=l[x].astype(np.int64)*b-a*mark
        assert v.sum()==0 and abs(v).max()<=b and np.all(v[P[x]==1]==-b)
        return v,b
    for x in bins:
        y=N-x
        u,b=centered(x)
        v,c=centered(y)
        mov.append((x,y,u,v,b*c))
    def pair(f,g):
        t=sum(int((f[x].astype(np.int64)*g[N-x]).sum()) for x in (I,N-I))
        s=F(t)
        for x,y,u,v,d in mov:
            for a,b in [(f,g),(g,f)]:
                s-=int((a[x].astype(np.int64)*b[y]).sum())
                s+=F(d*int(a[x].sum())*int(b[y].sum())-int(a[x]@u)*int(b[y]@v),len(x)*d)
        return np.array([F(t),s],dtype=object)
    G=pair(P,P)
    A,D,Z=pair(P,R),pair(O,R),pair(P-O,l*R)
    OO=pair(O,O)
    assert np.all(A-D-Z==2*(G-OO)) and G[1]==0
    A8,D6,X,Y=pair(P,W)/2,pair(V,J),pair(P,l*W)/2,pair(l*V,J)
    E1,E2=pair(P,U),pair(V*(l<0)-P,J)
    assert min(*E1,*E2)>=0 and np.all(2*G==A8-D6/2-X+Y/2+E1+E2)
    H2=pair(P,W*(om==2))/2
    assert np.all(G+H2>=A8-D6/2)
    # U deletes one end of each prime pair. Independent thinning does not.
    rng=np.random.default_rng(73+n)
    random=(rng.integers(0,2,N,dtype=np.int8)*2)
    color=random.copy()
    x=I[(P[I]*P[N-I])==1]
    color[N-x]=2-color[x]
    assert np.all(color[x]*color[N-x]==0)
    # K13-style coherent replacement on primes. 1-lambda' = 2P' there.
    def control(w):
        pp=w*P
        ll=l+2*(P-pp)
        gg=int(pair(pp,pp)[0])
        zz=pair(pp-O,ll*R)[0]
        assert 2*gg==pair(pp,R)[0]-D[0]-zz+2*OO[0]
        return gg,zz
    gu,zu=control(color)
    gr,zr=control(random)
    assert gu==0
    # Display only. No test depends on the approximation to S.
    scale=1.320323631693739*N/math.log(N)**2
    print('N',N,'G, independent',G[0],gr,'Z/B true,anti,U,ind',*[round(float(t)/scale,6) for t in (*Z,zu,zr)])
    if not detail: return
    print('rows true,anti counts')
    for name,vals in zip('G A D Z OO A8 D6 X Y E1 E2 H2'.split(),(G,A,D,Z,OO,A8,D6,X,Y,E1,E2,H2)):
        print(name,*(round(float(t),5) for t in vals))
    # Finite ordinary bounds from short divisibility moments on the true line.
    hit=sum((np.arange(N)%p==0).astype(np.int16) for p in (2,3,5,7,11))
    bd=[]
    for f,val in [(P,A),(O,D)]:
        lower=pair(f,1-hit+hit*(hit-1)//2-hit*(hit-1)*(hit-2)//6)[0]
        upper=pair(f,1-hit+hit*(hit-1)//2)[0]
        sel=pair(f,(3-2*hit)**2)[0]/9
        print('sieve bounds',lower,upper,sel)
        assert min(val)>=lower and max(val)<=min(upper,sel)
        bd.append((lower,min(upper,sel)))
    print('cut Z<=144 forces G>=',(bd[0][0]-bd[1][1]-144)/2)
    assert Z[0]<=144 and bd[0][0]>bd[1][1]+144
    def div(x,q): return (x%q==0).astype(np.int8)
    # Check finite aggregate CRT and mixed tolerances against the exact line.
    err=[F(0)]*3
    for x,y,u,v,d in mov:
        for xx,yy,uu,vv in [(x,y,u,v),(y,x,v,u)]:
            def diff(f,g):
                return abs(F(d*int(f.sum())*int(g.sum())-int(f@uu)*int(g@vv),len(xx)*d)-int((f*g).sum()))
            for e in range(1,65):
                g=div(yy,e)
                err[1]+=diff(P[xx],g)
                err[2]+=diff(J[xx],g)
                for a in range(1,65//e+1): err[0]+=diff(div(xx,a),g)
    print('CRT64, P64, J64 diff / N',*[float(t/N) for t in err])
    assert max(err)<F(N,100)
    # VS1 for all intervals, all j, q<=floor(N^.499). z rounded down to 17.
    assert n==20
    mat=vs_intervals(N,sm,mu,17)
    vmax=[F(0),F(0)]
    for arr in mat.values():
        fixed=arr.copy()
        fixed[:,I[keep]]=0
        coeff=[]
        for x,y,u,v,d in mov:
            low,high=arr[:,x]
            coeff.append((int(low.sum()),int(high.sum()),int(low@v),int(high@v)))
        for q in range(1,roof(N,499,1000)):
            def span(r):
                # Any interval endpoint difference is bounded by this range.
                return int(r[1,q::q].cumsum().max(initial=0)-r[0,q::q].cumsum().min(initial=0))
            vmax[0]+=span(arr)
            vmax[1]+=span(fixed)
            for (x,y,u,v,d),(al,ah,bl,bh) in zip(mov,coeff):
                idx=x%q==0
                # Per m the average lies between these endpoints, by positivity.
                # Python ints avoid overflow in the sum of numerators.
                pos=int(u[idx&(u>=0)].sum())
                neg=int(u[idx&(u<0)].sum())
                vmax[1]+=F(int(idx.sum())*d*max(abs(al),abs(ah))+(pos-neg)*max(abs(bl),abs(bh)),len(x)*d)
    print('VS1 upper / N',*[float(t/(128*N)) for t in vmax])
    assert max(vmax)<F(128*N,10)
    # Dense table compressed into exact type-pair cells, including unchanged edges.
    cut=[roof(N,1,10),roof(N,1,8),roof(N,1,6),roof(N,2,11),roof(N,1,3),roof(N,9,25)]
    code=100*np.minimum(om,8).astype(np.int32)+10*k+np.searchsorted(cut,sm,side='right')
    def counts(x): return Counter(map(int,code[x]))
    true=Counter(zip(map(int,code[I]),map(int,code[N-I])))
    tab=Counter(zip(map(int,code[I[~keep]]),map(int,code[N-I[~keep]])))
    for x,y,u,v,d in mov:
        a,b=counts(x),counts(y)
        for i in a:
            for j in b:
                tab[i,j]+=F(a[i]*b[j]*d-int(u[code[x]==i].sum())*int(v[code[y]==j].sum()),len(x)*d)
    assert min(tab.values())>=0
    assert sum(t for (i,j),t in tab.items() if i//100==j//100==1)==0
    for s in (0,1):
        for i in set(code[I])|set(code[N-I]):
            assert sum(t for ij,t in true.items() if ij[s]==i)==sum(t for ij,t in tab.items() if ij[s]==i)
    with open('cells.csv','w',newline='',encoding='utf-8') as out:
        wr=csv.writer(out)
        wr.writerow(['left','right','true_half','zero_half_exact'])
        for ij in sorted(set(true)|set(tab)): wr.writerow([*ij,true[ij],tab[ij]])
    print('thresholds',cut,'cells',len(set(true)|set(tab)))

if __name__=='__main__':
    dual()
    for n in (20,21,22,23):
        once(n,n==20)
