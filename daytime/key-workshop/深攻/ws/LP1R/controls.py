"""Control runs only. Reconstruct LA_T3b's 64-bin triples and the V deletion."""
from search import *
from collections import defaultdict
def original():
    by=defaultdict(lambda:[[],[]])
    for m,a,b in sieve():
        if len(a)!=2 or len(b)!=2 or a[0]<=75 or b[0]>1278 or b[1]<=3468: continue
        u=b[0]
        key=tuple(((d**8).bit_length()-1)//3 for d in (*a,m,*b,N-m))
        w=M.log(m)*M.log(u)
        y=sum(M.log(p) for p in a if 242<p<=1278)*M.log(u)
        by[key][int(y>0)].append((w,y,m,a,u))
    total=0.; n=0; res=defaultdict(float)
    for neg,pos in by.values():
        neg.sort();pos.sort(key=lambda r:-r[1])
        l=0;r=len(neg)-1
        for row in pos:
            w,y=row[:2]
            if l>=r:break
            a,b=neg[l][0],neg[r][0]
            if a+1.e-9<w<b-1.e-9:
                t=(b-w)/(b-a)
                for (_,_,m,f,u),h in zip([row,neg[l],neg[r]],[1,-t,t-1]):
                    for d in (1,*f):
                        if d<=3769:res[d]-=h*M.log(u)
                l+=1;r-=1;n+=1;total+=y
    d=max(res,key=lambda p:abs(res[p]))
    print('original edges, bins, triples, gain, d, unscaled residual',
          sum(len(a)+len(b) for a,b in by.values()),len(by),n,2*total/(N*1.320323631693739),d,res[d])

def pairs():
    p=np.ones(N,dtype=bool)
    p[:2]=False
    for d in range(2,M.isqrt(N)+1):
        if p[d]:p[d*d::d]=False
    m=np.flatnonzero(p[:N//2])
    pp=m[p[N-m]]
    sol=np.loadtxt('solution.csv',delimiter=',',dtype=np.int64)[:,0]
    assert not p[sol].any() and not p[N-sol].any()
    print('true and shadow pair count',len(pp),'V deletion',0,'G',2*np.dot(np.log(pp),np.log(N-pp))/(N*1.320323631693739))
if __name__=='__main__':
    pairs()
    original()
