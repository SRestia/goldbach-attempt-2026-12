"""Integer interval check. Only the default even sample range is covered."""
from fractions import Fraction as Q
from functools import lru_cache
from probe import sieve,hist,math
import csv,sys
L=416
D=10**120
s=Q(19,10)
b=math.prod((1-s/k)**2 for k in range(2,65))*math.prod((1-s/k)/(1+s/k) for k in range(6,65))
assert b>Q(1,10**14)
tail=(3**14*9**14*10**14)**2*Q(15,19)**(2*L+2)/(1-Q(15,19)**2)
assert tail<Q(1,10**15)
def ceil(a,b): return -(-a//b)
@lru_cache(None)
def logbounds(local):
    lo,hi=[0,0],[0,0]
    for j in range(2,L+1):
        ks=list(range(2,65))+(list(local) if j%2 else [])
        lo.append(sum(2*D//(k**j) for k in ks))
        hi.append(sum(ceil(2*D,k**j) for k in ks))
    return lo,hi
def certify(n,row):
    # At -t, the logarithmic derivative multiplied by t has nonnegative coefficients.
    h=list(map(int,row))
    assert sum(h)>0 and sum(h[15:])==0
    h=h[:15]
    total=sum(h)
    mean=sum(i*v for i,v in enumerate(h))
    local=tuple(k for k in range(6,65) if n%(k+1) and all((k+1)%d for d in range(2,math.isqrt(k+1)+1)))
    vl,vh=[v.copy() for v in logbounds(local)]
    vl[1]=D*mean//total
    vh[1]=ceil(D*mean,total)
    al,ah=[D],[D]
    for j in range(1,L+1):
        al.append(sum(x*y for x,y in zip(vl[1:j+1],reversed(al)))//(D*j))
        ah.append(ceil(sum(x*y for x,y in zip(vh[1:j+1],reversed(ah))),D*j))
    P=[(-1)**i*sum(math.comb(k,i)*v for k,v in enumerate(h)) for i in range(15)]
    lower=upper=0
    for j in range(3,L+1):
        u=sum(p*(al if p>=0 else ah)[j-i] for i,p in enumerate(P[:j+1]))
        v=sum(p*(ah if p>=0 else al)[j-i] for i,p in enumerate(P[:j+1]))
        assert u<=v
        lower+=max(0,u,-v)**2*9**j*4**(L-j)
        upper+=max(abs(u),abs(v))**2*9**j*4**(L-j)
    den=(total*D)**2*4**L
    return Q(lower,den),Q(upper,den)+tail
if __name__=='__main__':
    with open('检验.csv',encoding='utf-8-sig' if open('检验.csv','rb').read(2)!=b'\xff\xfe' else 'utf-16') as f:
        rows=list(csv.DictReader(f))
    o=sieve(max(int(r['n']) for r in rows))
    count=0
    for rec in rows:
        n=int(rec['n'])
        H=hist(n,o)
        assert n<7**9 and n%2==0 and sum(H[0])*2==int(rec['N']) and 2*H[0,0]==int(rec['pairs'])
        for i,name in enumerate(['truth','erase','U','Selberg','reflection','double']):
            lo,hi=certify(n,H[i])
            x=Q(rec[name])
            assert hi-lo<Q(1,10**12) and x-Q(1,10**7)<lo<=hi<x+Q(1,10**7)
            assert hi<Q(18,100) or lo>Q(18,100)
            if hi<Q(18,100):
                assert i==0
                count+=1
        print(n,'ok',flush=True)
    print('verified',len(rows)*6,'energies,',count,'truth passes')

