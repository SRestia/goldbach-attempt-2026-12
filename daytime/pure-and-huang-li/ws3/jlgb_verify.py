"""Recheck all finite statements with Python integers and trial division."""
import json
from math import isqrt
from collections import Counter
from pathlib import Path


def prime(n):
    return n > 1 and all(n%d for d in range(2,isqrt(n)+1))


def terms(n, N, D):
    m = N-n
    a, b = prime(n), prime(m)
    u = [d for d in range(1,D+1) if n%d == 0]
    v = [e for e in range(1,D+1) if m%e == 0]
    # For d=e the contribution to X(d,d) is twice the indicator.
    X = Counter((min(d,e),max(d,e)) for d in u for e in v)
    for d in u:
        if d in v:
            X[d,d] += 1
    if a:
        X.update((0,e) for e in v)
    if b:
        X.update((0,d) for d in u)
    return X, int(a)+int(b)


def check(ok):
    if not ok:
        raise ValueError("Integer verification failed")


def verify_8552(data):
    N, D = 8552, isqrt(8552)
    cols = [terms(x,N,D) for x in range(3,N//2,2)]
    T = [int(k==2) for _,k in cols]
    check(len(cols)==2137 and sum(T)==75)
    for name in ['omit7','omit5','threshold','box_count']:
        w = list(map(int,data[name]))
        check(len(w)==len(cols) and set(w)<={0,1,2})
        changes = Counter()
        for z,(rows,k) in zip(w,cols):
            for key,c in rows.items():
                changes[key] += (z-1)*c
        for (d,e),v in changes.items():
            if name == 'box_count':
                observed = d>0 or e==1
            else:
                omitted = {'omit7':7,'omit5':5,'threshold':None}[name]
                observed = d*e<105 or (d*e==105 and d!=omitted)
            if observed:
                check(v==0)
        target = sum(z*t for z,t in zip(w,T))
        check(target==int(name=='threshold'))
        drift = [changes[i,105//i] for i in (3,5,7)]
        print(name,'weights 0/1/2', [w.count(i) for i in range(3)],
              'PP', target, 'change at product 105',drift)
    for name,scale in [('two_rows',4), ('box_all',2)]:
        z = {(d,e):v for d,e,v in data[name]}
        check(len(z)==len(data[name]))
        for (d,e),v in z.items():
            check(all(type(t) is int for t in (d,e,v)))
            check(0<=d<=e<=D and e>0)
            if name=='two_rows':
                check(d*e<105 or (d,e) in [(5,21),(7,15)])
        diff = [scale*t-sum(c*z.get(key,0) for key,c in rows.items())
                for t,(rows,_) in zip(T,cols)]
        error = sum(map(abs,diff))
        check(error==(296 if name=='two_rows' else 0))
        print(name, 'coefficients',len(z),'scale',scale,'absolute residual',error,
              'lower bound',sum(T)-error//scale,'Y terms',sum(d==0 for d,e in z))


def verify_cycle(N, data):
    D = isqrt(N)
    pos,neg=data['plus'],data['minus']
    check(len(pos)+len(neg)==len(set(pos+neg))==(16 if N==27908 else 26))
    change, count = Counter(), Counter()
    for sign, points in [(1,pos),(-1,neg)]:
        for x in points:
            check(type(x) is int and 3<=x<N//2 and x%2==1)
            if N==32768:
                check(x>D)
            rows,k = terms(x,N,D)
            count[k,sign] += 1
            for key,c in rows.items():
                change[key] += sign*c
    check(all(z==0 for z in change.values()))
    check(count[2,1]==0 and count[2,-1]==1)
    print(N,'D',D,'PP baseline',sum(prime(x) and prime(N-x)
          for x in range(3,N//2,2)), 'PP/PC/CC (+,-)',
          [(count[i,1],count[i,-1]) for i in [2,1,0]],'all changes in X,Y zero')


if __name__=='__main__':
    raw=Path(__file__).with_name('jlgb_witnesses.json').read_text(encoding='utf-8')
    obj=json.loads(raw)
    verify_8552(obj['8552'])
    for centre in (27908,32768):
        verify_cycle(centre,obj[str(centre)])
    print('All integer checks passed.')
