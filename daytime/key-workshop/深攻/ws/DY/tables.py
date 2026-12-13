import csv, numpy as np, math
from probe import sieve,factor,calc

def refresh():
    # No large-prime edits for n <= 25, where the disjointness argument need not hold.
    m=10000
    ps,pr,mu,lam,f=sieve(m)
    rand=np.random.default_rng(2099).integers(0,2,size=m+1,dtype=np.int8)*2-1
    rand[mu==0]=0
    coins=np.random.default_rng(2016).random(len(ps)+m+1,dtype=np.float32)
    for name in ('samples.csv','split.csv'):
        rows=list(csv.reader(open(name)))
        for row in rows[1:]:
            n=int(row[0])
            if n>25: break
            vals=calc(n,ps,pr,mu,lam,f,rand,coins,factor(n)[0])
            for k in [5,9]:row[k]=str(vals[k])
        with open(name,'w',newline='') as out:csv.writer(out).writerows(rows)

def summary():
    r=list(csv.DictReader(open('split.csv')))
    for j in range(4,9):
        a=[x for x in r if x['group']=='random' and 10**j<=int(x['N'])<10**(j+1)]
        print(j,len(a))
        for key in ['Y','Z','Yr','Yl','Yf','Zr','Zl','Zf','short','difference','UY','IY','IP','P']:
            v=np.array([float(x[key]) for x in a]); f=a[abs(v).argmax()]
            print(key,*[round(t,6) for t in (v.mean(),np.sqrt((v*v).mean()),*np.quantile(abs(v),[.5,.95]),min(v),max(v))],f['N'],f['factors'])
    for x in r:
        if x['group'] in ['special','extra']:
            print(x['N'],*[round(float(x[k]),6) for k in ['Y','Z','short','difference','Yf','UY']])
    for j in [5,6,7,8]:
        a=[x for x in r if int(x['N'])>=10**j]
        print('all',j,len(a))
        for key in ['Y','Z','short','difference','UY','IY','Yf']:
            v=np.array([float(x[key]) for x in a])
            print(key,round(min(v),6),a[v.argmin()]['N'],round(max(v),6),a[v.argmax()]['N'])
        for k in [True,False]:
            t=[float(x['Yf']) for x in a if (int(x['N'])%3==0)==k and x['group']=='random']
            print('fake',k,len(t),np.mean(t))
    for n in [60060,1021020,1214494,19399380]:
        row=next(x for x in r if int(x['N'])==n)
        ps,pr,mu,lam,f=sieve(n)
        l=math.log(n); s=factor(n)[0]; d=np.arange(1,n);v=n-d
        b=d[(d>n**.502)&(v>n**.499)];v=n-b
        z=(.499*l-np.log(b))*(.499*l-np.log(v))*mu[b]*mu[v]*l*l/n
        print(n,'Z coprime and noncoprime',z[np.gcd(n,b)==1].sum(),z[np.gcd(n,b)>1].sum())
        assert abs(z.sum()-float(row['Z']))<1e-6
        lo=np.zeros(n+1,dtype=np.int32)
        for q in ps[ps<=n**.4][::-1]:lo[q::q]=q
        p=ps[ps*2<n];t=n-p
        short=np.sum(np.log(p.astype(float))*mu[t]*(lo[t]>0))*l/s/n
        assert abs(short-float(row['short']))<1e-7
if __name__=='__main__':
    refresh()
    summary()
