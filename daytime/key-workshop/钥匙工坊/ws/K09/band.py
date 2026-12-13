"""Independent least-prime-factor histogram and exact finite LP checks."""
import k09 as K
import numpy as np
import csv
from math import isqrt, log

def upper(n):
    v = int(n**.498)
    assert v**500<=n**249<(v+1)**500
    return v

def main():
    N=max(K.targets)
    P,p,om=K.tables(N)
    least = np.zeros(N+1,np.int32)
    for r in p[p<=isqrt(N)][::-1]:
        least[r*r::r]=r
    assert np.array_equal(least[2:]==0,P[2:])
    with open("measure.csv",encoding="utf-8") as f,open("band.csv","w",encoding="utf-8",newline="") as g:
        rows=csv.DictReader(f)
        out=csv.writer(g)
        out.writerow("n,model,M0,B,middle,tail,blocked,Y8,Y_over_H,Y_over_M0,LP_margin8".split(","))
        for n in K.targets:
            pp,uu,c,h=K.sample(n,P,p,om)
            for ps,k in [(pp,1),(uu,2)]:
                row=next(rows)
                assert int(row['n'])==n and row['model']==('P' if k==1 else 'U*')
                m=n-ps
                m=m[m>K.root(n**19,25)]
                r=least[m]
                z0,z1=K.root(n,8),K.root(n**6,25)
                B=k*np.count_nonzero((r>z0)&(r<=z1))
                middle=k*np.count_nonzero((r>z1)&(r<=upper(n)))
                tail=k*np.count_nonzero(r>upper(n))
                single=k*np.count_nonzero(r==0)
                blocked=0 if k==1 else single
                M0=B+middle+tail+single
                assert M0-B==int(row['M']) and single==int(row['c1'])
                def counts(x):
                    j=least[x]
                    if not np.any(j):
                        return 1
                    idx=j>0
                    t=np.ones_like(x)
                    t[idx]+=counts(x[idx]//j[idx])
                    return t
                hist=(k*np.bincount(counts(m[(r==0)|(r>z1)]),minlength=5)[1:]).tolist()
                assert hist==list(map(int,[row['c1'],row['c2'],row['c3'],row['c4']]))
                A,D,E=single-blocked+hist[3],hist[1]+blocked,6*hist[2]
                assert (A-D)**2+(A-E)**2+(D-E)**2==2*int(row['norm2'])
                Y8=8*B+9*(middle+blocked)
                H=float(row['S_approx'])*n/log(n)**2
                margin=8*M0-Y8-9*tail
                assert margin==9*(single-blocked)-(M0-B)
                data=[n,row['model'],M0,B,middle,tail,blocked,Y8,Y8/8/H,Y8/8/M0,margin]
                out.writerow(data)
                print(n,row['model'],round(Y8/8/H,4),round(Y8/8/M0,4),margin)

if __name__=='__main__':
    main()
