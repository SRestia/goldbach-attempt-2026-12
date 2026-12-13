"""Two-scale ordinary factor-count test; all comparisons are rational."""
from fractions import Fraction as Q
from pathlib import Path
import csv
from jlgb_shape import omega_odd, hist, dec


def stats(freq,t):
    p=[(k,n*t**(k-1)) for k,n in enumerate(freq) if k and n]
    F=sum(v for k,v in p)
    M=sum(k*v for k,v in p)/F
    V=sum((k-M)**2*v for k,v in p)/F
    return F,M,V


def kernel(k):
    return (k-2)*(1-3*Q(k-2,2**(k-1)))


def compare(freq,t):
    F,M,V=stats(freq,t)
    G,m,v=stats(freq,t/2)
    d=M-2-3*G*v/F
    c=sum(n*kernel(k)*t**(k-1) for k,n in enumerate(freq) if k>=3)
    assert all(kernel(k)>=Q(k-2,4) for k in range(3,len(freq)))
    assert 4*freq[1]==c-F*d+3*G*(m-2)**2
    return [F,M,V,G,m,v,d,c]


def row(n,omega):
    j,z,histogram,old=hist(n,omega)
    freq=[0]*max(5,len(old))
    for (k,h),v in histogram.items():
        freq[k]+=v
    q=freq.copy()
    q[1]=0
    out=[n,j,sum(freq),*freq[1:5]]
    for t in [Q(1,j),Q(1,2*j),Q(1,4*j)]:
        assert t*t*n>=1
        a=compare(freq,t)
        b=compare(q,t)
        # Compare with t^31. For the broader analytic bound at
        # sufficiently large N, this stricter comparison suffices.
        out.extend([*(dec(v) for v in a),dec(b[-2]),int(a[-2]<=t**31),int(b[-2]<=t**31)])
    return out


if __name__=='__main__':
    with Path(__file__).with_name('jlgb_shape.csv').open(encoding='utf-8') as f:
        ns=[int(v['N']) for v in csv.DictReader(f)]
    om=omega_odd(max(ns))
    rows=[row(n,om) for n in ns]
    assert all(len(r)==40 for r in rows)
    with Path(__file__).with_name('jlgb_twoscale.csv').open('w',encoding='utf-8',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['N','J','trials','R','a2','a3','a4']+
                        [v+'_'+tag for tag in ['1J','2J','4J']
                         for v in ['F','M','V','Fhalf','Mhalf','Vhalf','D','C','zero_D','pass','zero_pass']])
        writer.writerows(rows)
    for start in (7,18,29):
        print(start,'tested',len(rows),'pass, zero_pass',
              sum(r[start+9] for r in rows),sum(r[start+10] for r in rows),
              'max D',max((r[start+6],r[0]) for r in rows),
              'min zero_D',min((r[start+8],r[0]) for r in rows))
    print('last',rows[-1])
