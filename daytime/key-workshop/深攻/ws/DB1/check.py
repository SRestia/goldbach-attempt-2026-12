"""Run after rows.py. Verify diagnostics and print tables. No output files."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS'):
    os.environ[key]='1'
import csv,collections,math,sys
import numpy as np
import rows

def audit():
    n=1<<20
    r=n**.499
    R,D=int(r),int(n**.502)
    mu,s,p=rows.sieve(n)
    c=np.zeros((n+1,8))
    rows.fill(c,mu,s,r)
    for i in range(2):
        sg=np.random.default_rng([n,i]).integers(0,2,n+1,dtype=np.int8)*2-1
        rows.change(c,mu,p,sg,D,2+3*i)
    v=np.zeros_like(c)
    for d in range(1,10001):
        v[d:10001:d]+=c[d]
    for i in range(1,10001):
        t=i
        fac=[]
        for a in range(2,math.isqrt(i)+1):
            while t%a==0: fac.append(a); t//=a
        if t>1: fac.append(t)
        assert mu[i]==((-1)**len(fac) if len(set(fac))==len(fac) else 0)
        assert v[i,1]==1+(-1)**len(fac)
        assert abs(v[i,0]-(math.log(r) if i==1 else math.log(fac[0]) if len(set(fac))==1 else 0))<1e-10
    # Check six individual rows both boxes via vectorized filtering, no CRT.
    for a,b in [(1,1),(1,2),(2,1),(2,2),(1,3),(3,1)]:
        d=np.arange(R+1,(n-b*(R+1))//a+1)
        d=d[(n-a*d)%b==0]
        e=(n-a*d)//b
        for box,ok in [(1,d>D),(2,(d<=D)&(e>D))]:
            z=c[d[ok]]*c[e[ok]]
            t=z.sum(axis=0)/n
            diag=(z*z).sum(axis=0)*math.lcm(a,b)/n**2
            for h,(key,it) in enumerate([('true',0),('selberg',0),('zero',0),('ind',0),('V',0),('zero',1),('ind',1),('V',1)]):
                ref=data[20,key,it][box,str(10*a+b)]
                assert np.allclose(ref,[int(len(z)>0),len(z),t[h],math.lcm(a,b)*t[h]**2,diag[h],math.lcm(a,b)*t[h]**2-diag[h]],atol=1e-10,rtol=1e-10)
    print('sieve, inversion and individual rows OK')

data=collections.defaultdict(dict)
for f in sys.argv[1:] or ['small.csv','large.csv']:
    with open(f,newline='') as src:
        for row in csv.DictReader(src):
            j=int(row['j'])
            item=data[j,row['name'],int(row['trial'])]
            item[int(row['box']),row['group']]=np.array([float(row[k]) for k in ['rows','points','T_N','E','diag','O']])
if (20,'true',0) in data: audit()
def fmt(v): return ' '.join('%.8g'%x for x in v)
for j in sorted({k[0] for k in data}):
    diff=[]
    for i in range(8):
        z=data[j,'zero',i]
        ind=data[j,'ind',i]
        for key in z:
            if key[1]!='11': assert np.array_equal(z[key],ind[key])
        diff.append(z[2,'11'][5]-ind[2,'11'][5])
    print(j,'maxdiffII',max(map(abs,diff)))
    for name in ['true','zero','ind','V','selberg']:
        arr=[]
        for i in range(1 if name in ['true','selberg'] else 8):
            v=data[j,name,i]
            assert len(v)==22
            for x in v.values(): assert abs(x[3]-x[4]-x[5])<1e-8
            tot=sum(v.values())
            t=v[1,'11']
            other=tot-t
            arr.append([t[2],t[3],t[5],other[3],other[5],tot[5],tot[0],tot[1]])
        vals=np.array(arr)
        print(name,fmt(vals.mean(axis=0)), 'rest min-max-sd',fmt([min(vals[:,4]),max(vals[:,4]),np.std(vals[:,4])]))
        if name=='true':
            print('I rows',fmt([v[1,x][3] for x in ['12','21','22','13','31']]),'II',fmt(sum(y[3:6] for k,y in v.items() if k[0]==2)))
            print('I bands',fmt([v[1,x][3] for x in ['rest16','17-256','257-4096','4097-65536','65537+']]))
