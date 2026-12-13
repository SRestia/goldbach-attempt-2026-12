"""Sanity checks on exported rows, and a few direct weighted neighboring sums."""
from audit import np,N,arb,log,json,Path,csv,psi,sc,primes,digest
assert __debug__
def verify():
    s=json.loads(Path('summary.json').read_text())
    assert s['sha256']['colors.npz']==digest('colors.npz')
    norm=arb(s['normalization'])
    z=np.load('colors.npz')
    ps=z['prime']
    assert np.array_equal(ps,np.flatnonzero(primes()))
    pp=ps[(ps>=29)&(ps<=75)].tolist()
    bb=ps[(ps>=243)&(ps<=1278)].tolist()
    with open('moments.csv') as f:rows={(t['kind'],int(t['d'])):t for t in csv.DictReader(f)}
    with open('universal.csv') as f:univ={int(t['d']):t for t in csv.DictReader(f)}
    assert len(rows)==8802 and len(univ)==1264
    support=sum(int(t['odd_nonzero'])>0 for t in univ.values())
    assert support==977
    for d,t in univ.items():
        assert int(t['sign_lo_e30'])>0 and int(t['product_lo_e30'])>0
        assert (int(t['twist_lo_e30'])>0)==(int(t['odd_nonzero'])>0)
        assert t['edges']==rows['mix',d]['edges']
    for n,k in s['models'].items():
        if n=='true': continue
        for g in ('short','log','mix'):
            vals={d:arb(x[n+'_delta']) for (gg,d),x in rows.items() if gg==g}
            assert sum(not v.contains(0) for v in vals.values())==k[g][0]
            if k[g][0]:
                j=k[g][1]
                assert all(d==j or abs(vals[j])>abs(v) for d,v in vals.items())
                assert arb(k[g][2]).overlaps(vals[j])
        for x in rows.values():
            u=arb(x[n+'_delta'])
            assert (arb(x['true_raw'])+u).overlaps(arb(x[n+'_raw']))
            assert (u*norm).overlaps(arb(x[n+'_norm_delta']))
    # Prime columns: reconstruct directly from ALL 1823 nonempty joint rows via domain.
    from audit import domain,D,divs
    totals={b:arb(0) for b in bb}
    for m,a,b in domain():
        if not any(243<=q<=1278 for q in a):continue
        v=D(b)
        ds=divs(a)
        for q in a:
            if q not in totals:continue
            totals[q]-=v*log(q)*sum((-1)**sum(d%p==0 for p in a)*psi(d) for d in ds if d<=75 and d%q)
    assert (sum(totals.values())*norm).overlaps(arb(s['models']['true']['value']))
    with open('columns.csv','w',newline='') as f:
        out=csv.writer(f)
        names=['MC','U','Star2','Half']
        out.writerow(['b','band_raw',*names])
        result={}
        for n in names:
            result[n]=z[n][np.searchsorted(ps,bb)]
            u=sum(int(i)*t for i,t in zip(result[n],totals.values()))*norm/(2 if n=='Star2' else 1)
            assert u.overlaps(arb(s['column_delta'][n]))
        for j,(b,v) in enumerate(totals.items()):
            out.writerow([b,sc(v),*[int(result[n][j]) for n in names]])
    print('Export and column checks passed')
    q=primes()
    with open('neighbors.csv','w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['s','unordered','truth_R','MC_R','U_R','Star_R','Half_R','MC_ratio','U_ratio','Star_ratio','Half_ratio'])
        for h in (-100,-10,-4,-2,0,2,4,10,100):
            t=N+h
            a=ps[ps<=t//2]
            a=a[q[t-a]]
            b=t-a
            i=np.searchsorted(ps,a)
            j=np.searchsorted(ps,b)
            wts=[(1 if x==y else 2)*log(x)*log(y) for x,y in zip(a.tolist(),b.tolist())]
            R=sum(wts)
            result=[]
            for n in names:
                col=z[n].astype(np.int32)
                k=2 if n=='Star2' else 1
                c=(k+col[i])*(k+col[j])
                result.append(sum((v*p for v,p in zip(wts,c.tolist())),arb(0))/(k*k))
            if h==0:assert result[0].is_zero() and result[1].is_zero() and result[2].overlaps(R)
            out.writerow([t,len(a),sc(R),*map(sc,result),*[sc(v/R) for v in result]])
            print(t,len(a),*[round(float(v/R),6) for v in result])
if __name__=='__main__':verify()
