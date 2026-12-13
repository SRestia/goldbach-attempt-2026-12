"""Run in SH1, D:/anaconda/python.exe -B audit.py (after colors.py)."""
from colors import primes,N,np,math,json
from flint import arb,ctx
from pathlib import Path
import csv,hashlib
from functools import lru_cache
from collections import defaultdict
from itertools import combinations
assert __debug__
ctx.prec=160
ctx.threads=1
L=arb(N).log()
@lru_cache(None)
def log(n): return arb(int(n)).log()
def step(t):
    if t<=0:return arb(0)
    if t>=1:return arb(1)
    a=(-1/t).exp()
    return a/(a+(-1/(1-t)).exp())
@lru_cache(None)
def psi(p):return step((26-100*log(p)/L)/7)
@lru_cache(None)
def w(u):return step((49-100*log(u)/L)/6)
def divs(f):
    return [math.prod(a) for i in range(len(f)+1) for a in combinations(f,i)]
def D(f):
    # Lambda = 0. Exact simplification handles equal semiprime kernels.
    if len(f)==2 and f[0]<=1278 and f[1]>3468:return -log(f[0])
    r=math.prod(f)
    coeff=dict.fromkeys(f,0)
    v=arb(0)
    for i in range(len(f)+1):
        for a in combinations(f,i):
            e=math.prod(a)
            if e>3468:continue
            if e<=1278:
                for p in f:
                    if p not in a:coeff[p]-=(-1)**i
            else:v-=(-1)**i*w(e)*log(r//e)
    return v+sum(log(p)*k for p,k in coeff.items() if k)
def domain():
    tab=np.zeros(N//2,np.int32)
    for p in range(4095,2,-2):tab[p*p//2::p]=p
    def fac(n):
        a=[]
        while n>1:
            p=int(tab[n//2]) or n
            if a and p==a[-1]:return ()
            a.append(p)
            n//=p
        return tuple(a)
    mm=np.arange(3,N//2,2,dtype=np.int32)
    x=tab[mm//2]
    y=tab[(N-mm)//2]
    E=[(m,a,b) for m in mm[(x>=29)&(y>=29)].tolist() if (a:=fac(m)) and (b:=fac(N-m))]
    assert len(E)==107096
    return E
def rematch(E,c):
    # RWB_C/shadow.py: full symmetric permutation. The original m remains the row label.
    fac={}
    for m,a,b in E:
        if len(a)==len(b)==2 and min(a[0],b[0])**20>N**c:
            fac[m]=a
            fac[N-m]=b
    x=np.array(sorted(fac),np.int64)
    p,q=np.array([fac[t] for t in x]).T
    t=np.floor(np.log2(p)*5).astype(int)
    assert all((int(a)**5).bit_length()-1==b for a,b in zip(p,t))
    u=x[np.lexsort((q,t))].reshape(-1,2).copy()
    rng=np.random.default_rng(N)
    for i in np.flatnonzero(np.gcd(u[:,0],u[:,1])>1):
        a,b=u[i]
        if math.gcd(a,b)==1:continue
        for radius in [16,128,4096,len(u)]:
            k=rng.integers(max(i-radius,0),min(len(u),i+radius+1),64)
            good=(np.gcd(a,u[k,1])==1)&(np.gcd(b,u[k,0])==1)&(k!=i)
            if good.any():
                j=k[good][0]
                u[i,1],u[j,1]=u[j,1],u[i,1]
                break
        else:raise ValueError(i)
    assert np.array_equal(np.sort(u.ravel()),x) and (np.gcd(u[:,0],u[:,1])==1).all()
    pi=dict(zip(u.ravel().tolist(),u[:,::-1].flatten().tolist()))
    assert all(pi[y]==x for x,y in pi.items())
    return pi,fac
def sc(x):
    return '0' if x.is_zero() else x.str(17)
def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def main():
    base=Path('../LP1P')
    cert=json.loads((base/'certificate.json').read_bytes())
    dual=json.loads((base/'dual.json').read_bytes())
    assert len(cert['points'])==29794 and cert['den']==10**14
    add={d:(p,b) for d,p,b,_ in dual['additional']}
    assert len(add)==len(dual['additional'])==1264 and min(add)==7279 and max(add)==dual['cut']==45251
    assert 27<(arb(35)/100*L.root(5)**4).exp()<28
    for a,b,d in [(19,100,23),(26,100,75),(33,100,242),(43,100,1278),(49,100,3468),(99,200,3769)]:
        assert d**b < N**a < (d+1)**b
    s=primes()
    colors=np.load('colors.npz')
    ps=colors['prime']
    assert np.array_equal(ps,np.flatnonzero(s))
    S=arb(2)
    for p in ps[1:np.searchsorted(ps,2**18)].tolist():S*=1-arb(1)/(p-1)**2
    F=2/(N*S)
    # Enclose normalization using full integer telescoping tail.
    F=F.union(F*262144/262143)
    print('Normalization',F,flush=True)
    ix=ps[ps<N//2]
    ix=ix[s[N-ix]]
    assert len(ix)==45746
    meta={'sha256':{f.name:digest(f) for f in [base/'certificate.json',base/'dual.json',Path('colors.npz')]},
          'normalization':str(F),'pairs':{'truth':len(ix)},'permutations':{}}
    arrays={}
    for name in ('MC','U','Half','Star2'):
        z=np.zeros(N,np.int8)
        z[ps[ps<N]]=colors[name][:np.searchsorted(ps,N)]
        arrays[name]=z
        if name=='Star2':
            assert (z[ix]==0).all() and (z[N-ix]==0).all()
            a,k,b=colors['edges'].T
            assert (a+k*b==N).all() and s[a].all() and s[b].all() and (z[a]==z[b]).all() and (abs(z[a])==1).all()
            assert 2*len(a)==np.count_nonzero(z)+len(a)-len(np.unique(b))
            meta['star']=[len(a),len(np.unique(b))]
        else:
            if name!='Half':assert (z[ix]+z[N-ix]==0).all()
            assert (abs(z[ps[ps<N]])==1).all()
        meta['pairs'][name]=int(np.count_nonzero((z[ix]>-1)&(z[N-ix]>-1))) if name!='Star2' else len(ix)
    E=domain()
    Em={m for m,a,b in E}
    assert all(m in Em for m,_ in cert['points'])
    mx={p*q:(p,q) for m,a,b in E for p in a if p<=75 for q in a if 243<=q<=1278}
    assert len(mx)==1823 and max(mx)==93221 and {d:t for d,t in mx.items() if d<=45251}==add
    perms={name:rematch(E,c) for name,c in [('RWB30',6),('RWB25',5)]}
    with open('perms.csv','w',newline='') as file:
        out=csv.writer(file)
        out.writerow(['model','x','pi_x'])
        for name,(pi,fac) in perms.items():
            meta['permutations'][name]=[len(pi)//2,sum(pi[m]!=N-m for m in pi if m<N//2),sum(pi[m]<N//2 for m in pi if m<N//2)]
            out.writerows((name,x,pi[x]) for x in sorted(pi))
    print(meta,flush=True)
    groups={'short':range(1,3770),'log':range(1,3770),'mix':sorted(add)}
    keys=[(g,d) for g,ds in groups.items() for d in ds]
    extra=['D5long','RWB30','RWB25','MCleft','MCright','MCprod','MCnu','Uleft','Uright','Uprod','Unu','Starnu']
    names=['true']+extra
    rows={n:defaultdict(arb) for n in names}
    band={n:arb(0) for n in names}
    cols={n:arb(0) for n in arrays}
    affected=defaultdict(int)
    weight=defaultdict(int)
    tail=arb(0)
    def product(z,f):return math.prod(int(z[p]) for p in f)
    def starchi(f):
        return math.prod(arb(1) if p<=129 else arb(int(arrays['Star2'][p]))/2 for p in f)
    for m,a,b in E:
        r=N-m
        v=D(b)
        sm=sum((psi(p) for p in a if p<=75),arb(0))
        B=[q for q in a if 243<=q<=1278]
        cost=(sm-1)*sum(map(log,B),arb(0))
        for q in B:
            for p in a:
                if p<=75 and p*q>45251:tail+=psi(p)*log(q)*abs(v)
        dm=divs(a)
        ds=[d for d in dm if d<=3769]
        joint=[d for d in dm if d in add]
        for d in ds+joint:weight[d]+=1
        ca=product(arrays['MC'],a)
        cb=product(arrays['MC'],b)
        ua=product(arrays['U'],a)
        ub=product(arrays['U'],b)
        delta={'true':v,'D5long':v*((len(a)+len(b))%2),'MCleft':ca*v,
               'MCright':cb*v,'Uleft':ua*v,'Uright':ub*v,'Uprod':((1+ua)*(1+ub)-1)*v,
               'MCprod':((1+ca)*(1+cb)-1)*v,'MCnu':2*cb*(len(b)%2)*v,
               'Unu':2*ub*(len(b)%2)*v,
               'Starnu':2*starchi(b)*(len(b)%2)*v}
        for n,(pi,fac) in perms.items():
            if m in pi:
                b1=fac[pi[m]]
                if b1==b or b[0]==b1[0]<=1278 and min(b[1],b1[1])>3468:continue
                delta[n]=D(b1)-v
        for n,value in delta.items():
            if value.is_zero():continue
            affected[n]+=1
            band[n]+=cost*value
            vl=log(m)*value
            rr=rows[n]
            for d in ds:
                rr['short',d]+=value
                rr['log',d]+=vl
            for d in joint:rr['mix',d]+=value
        for q in B:
            for n,z in arrays.items():
                cols[n]+=(sm-1)*log(q)*v*int(z[q])/(2 if n=='Star2' else 1)
    assert F*tail<arb('.000992')
    print('tail',F*tail,'touched',dict(affected),flush=True)
    meta.update({'edges':len(E),'nonempty_short':sum(weight[d]>0 for d in groups['short']),
                 'box_tail':str(F*tail),'nonzero_kernel_terms':dict(affected)})
    assert all(weight[d] for d in add)
    aliases=['MC','U','Star','Half','D5bare','RWBfixed']
    for n in aliases:rows[n]=defaultdict(arb);band[n]=arb(0)
    with open('moments.csv','w',newline='') as file:
        out=csv.writer(file)
        out.writerow(['kind','d','p','b','edges','true_raw']+[n+k for n in aliases+extra for k in ['_raw','_delta','_norm_delta']])
        for g,d in keys:
            x=rows['true'][g,d]
            line=[g,d,*add.get(d,('','')),weight[d],sc(x)]
            for n in aliases+extra:
                a=rows[n][g,d]
                line.extend((sc(x+a),sc(a),sc(a*F)))
            out.writerow(line)
    meta['models']={}
    for n in ['true']+aliases+extra:
        v=band[n] if n!='true' else arb(0)
        result={'delta':sc(v*F),'value':sc((v+band['true'])*F)}
        assert abs(v*F)<arb('.001') or abs(v*F)>arb('.001')
        for g,ds in groups.items():
            active={d:rows[n][g,d] for d in ds if n!='true' and not rows[n][g,d].is_zero()}
            bad=[d for d,u in active.items() if u.contains(0)]
            if bad:print('ambiguous',n,g,len(bad),bad[:10],flush=True)
            assert not bad
            if not active:result[g]=[0,None,'0','0'];continue
            d=max(active,key=lambda k:float(abs(active[k])))
            a=active[d]
            assert all(t==d or abs(u)<abs(a) for t,u in active.items())
            result[g]=[len(active),d,sc(a),sc(a*F)]
        meta['models'][n]=result
        print(n,result,flush=True)
    meta['column_delta']={n:sc(v*F) for n,v in cols.items()}
    for n,v in cols.items():
        assert abs(v*F)>arb('.001') if n!='Star2' else v.is_zero()
    print('columns',meta['column_delta'],flush=True)
    with open('summary.json','w') as file:json.dump(meta,file,indent=2)
if __name__=='__main__':main()
