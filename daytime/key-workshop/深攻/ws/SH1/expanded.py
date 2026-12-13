"""Sensitivity check outside LP support. Right prime replacement in Lambda-A on full R.
Also verify both factorizations of D and column changes, without regenerating colors."""
from audit import N,np,arb,json,math,defaultdict,csv,Path,divs,log,D,w,psi,sc,primes
assert __debug__
def run():
    C=np.load('colors.npz')
    s=primes()
    z={}
    for n in ('MC','U','Star2','Half'):
        z[n]=np.zeros(N,np.int8)
        z[n][np.flatnonzero(s[:N])]=C[n][:np.count_nonzero(s[:N])]
    norm=arb(json.loads(Path('summary.json').read_text())['normalization'])
    add={d for d,p,b,h in json.loads(Path('../LP1P/dual.json').read_bytes())['additional']}
    def fac(t):
        a=[]
        while t>1:
            q=int(sp[t]) or t
            if q<=27 or (a and a[-1]==q):return ()
            a.append(q)
            t//=q
        return tuple(a)
    sp=np.zeros(N,np.int32)
    for p in np.flatnonzero(s[:4097])[::-1].tolist(): sp[p*p::p]=p
    m0=np.arange(3,N//2,2,dtype=np.int32)
    idx=((sp[m0]==0)|(sp[m0]>=29))&((sp[N-m0]==0)|(sp[N-m0]>=29))
    rows={n:defaultdict(arb) for n in ['true',*z]}
    bands=defaultdict(arb)
    counts=defaultdict(int)
    for m in m0[idx].tolist():
        r=N-m
        a,b=fac(m),fac(r)
        if not a or not b:continue
        counts[str((len(a)==1,len(b)==1))]+=1
        ds=divs(a)
        short=[d for d in ds if d<=3769]
        mix=add.intersection(ds)
        val={}
        if len(b)==1:
            for n,c in z.items():
                if c[r]:val[n]=log(r)*int(c[r])/(2 if n=='Star2' else 1)
        else:
            v=D(b)
            # independent long-divisor formula via complementary divisor t
            h=arb(0)
            for t in divs(b):
                e=r//t
                if e<=1278 or t==1: continue
                sign=(-1)**sum(e%p==0 for p in b)
                h+=sign*(1-w(e))*log(t)
            assert abs(h-v)<arb('1e-37')
            val['true']=v
        cost=arb(0)
        if len(a)>1:
            for q in a:
                if 243<=q<=1278:
                    # directly c(m/q) by divisor sum
                    coeff=-sum((-1)**sum(d%p==0 for p in a)*psi(d) for d in ds if d<=75 and d%q)
                    cost+=coeff*log(q)
        for n,v in val.items():
            bands[n]+=cost*v
            u=log(m)*v
            for d in short:
                rows[n]['short',d]+=v
                rows[n]['log',d]+=u
            for d in mix:rows[n]['mix',d]+=v
    print('counts',dict(counts))
    info={'counts':dict(counts)}
    assert counts['(False, False)']==107096
    with open('expanded.csv','w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['kind','d','true_raw']+[n+x for n in z for x in ('_raw','_delta','_norm_delta')])
        for g,ds in [('short',range(1,3770)),('log',range(1,3770)),('mix',sorted(add))]:
            for d in ds:
                v=rows['true'][g,d]
                line=[g,d,sc(v)]
                for n in z:
                    a=rows[n][g,d]
                    line.extend([sc(v+a),sc(a),sc(a*norm)])
                out.writerow(line)
    for n in rows:
        result={'band_value_or_delta':sc(bands[n]*norm)}
        if n!='true':
            for g in ('short','log','mix'):
                rr={d:v for (kind,d),v in rows[n].items() if kind==g and not v.is_zero()}
                if not rr:result[g]=[0,None,'0','0'];continue
                assert not any(v.contains(0) for v in rr.values())
                d=max(rr,key=lambda d:float(abs(rr[d])))
                assert all(d==k or abs(v)<abs(rr[d]) for k,v in rr.items())
                result[g]=[len(rr),d,sc(rr[d]),sc(rr[d]*norm)]
        info[n]=result
        print(n,result)
    Path('expanded.json').write_text(json.dumps(info,indent=2))
if __name__=='__main__':run()
