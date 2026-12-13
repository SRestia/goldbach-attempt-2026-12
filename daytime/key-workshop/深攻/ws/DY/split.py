import math, csv, numpy as np
from probe import wheel,njit,factor,sieve,calc

@njit
def balanced(n,ps,pr):
    w=wheel(math.exp(math.log(math.log(n))**2/4),ps)
    b=g=0.
    for i in range(np.searchsorted(ps,n**.4,side='right'),len(ps)):
        q=ps[i]
        if q*q>=n:break
        start=max(i+1,np.searchsorted(ps,n//(2*q)+1))
        for j in range(start,len(ps)):
            p=n-q*ps[j]
            if p<1: break
            if p%2==0 and p>2 and w[p%len(w)]==0: continue
            if pr[p]:b+=math.log(p)
            g+=w[p%len(w)]
    return b,g

def extra():
    stop=20000000
    ps,pr,mu,lam,f=sieve(stop)
    rand=np.random.default_rng(2099).integers(0,2,size=stop+1,dtype=np.int8)*2-1
    rand[mu==0]=0
    coins=np.random.default_rng(2016).random(len(ps)+stop+1,dtype=np.float32)
    for n in [13784,60060,133072,180180,510510,1021020,1214494,2042040,3063060,4084080,5105100,10210200,19399380]:
        sg,fac=factor(n)
        yield [*calc(n,ps,pr,mu,lam,f,rand,coins,sg),fac,'extra']

if __name__=='__main__':
    rows=list(csv.reader(open('samples.csv')))
    assert int(rows[-1][0])==10**9
    rows.extend(extra())
    ps=np.arange(300001,dtype=np.int64)
    pr=np.ones(500000001,dtype=np.bool_);pr[:2]=False
    for i in range(2,22361):
        if pr[i]: pr[i*i::i]=False
    ps=ps[pr[ps]]
    with open('split.csv','w',newline='') as out:
        wr=csv.writer(out);wr.writerow(rows[0]+['balanced','Wbalanced','short','Wshort','difference'])
        for r in rows[1:]:
            n=int(r[0]); h=math.log(n)/n/float(r[1])
            b,g=balanced(n,ps,pr)
            t=float(r[2])+float(r[10])-b*h
            v=float(r[17])-g*h
            wr.writerow([*r,b*h,g*h,t,v,t-v])
    print(len(rows)-1)
