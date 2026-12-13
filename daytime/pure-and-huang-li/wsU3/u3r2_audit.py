"""Independent stdlib audit of the Ji-Lab U3 round-two JSON lines.

No NTT, numpy, numba or imported companion code. Sieve odd composites
by overwriting, so the *largest* prime factor is stored. Work in wsU3.
"""
from argparse import ArgumentParser
from array import array
from fractions import Fraction
from json import dumps, loads
from math import ceil, gcd, prod

Q, LL, LH, SCALE = 2**18, 181704, 181705, 512
K, R, U = 2**30, 2**20, 2**15
TABLE = [(i**SCALE).bit_length()-1 for i in range(8193)]


def logs(n):
    a = max(0,n.bit_length()-13)
    i = n >> a
    return (TABLE[i]+a*512,TABLE[i+int(a>0)]+a*512+1)


def read(stem):
    with open('u3r2_'+stem+'.jsonl',encoding='ascii') as f:
        rows = [loads(s) for s in f if s.strip()]
    assert len(set(row['X'] for row in rows))==len(rows)
    return {row['X']:row for row in rows}


def lpf(x):
    largest = array('I',[0])*(x//2)
    primes = []
    for p in range(3,x,2):
        if not largest[p//2]:
            primes.append(p)
            if 3*p<x:
                for j in range((3*p)//2,x//2,p):
                    largest[j] = p
    return largest,primes


def factor(n,largest):
    while not n%2:
        n //= 2
    factors = []
    while n>1:
        q = largest[n//2] or n
        factors.append(q)
        while n%q==0:
            n //= q
    return factors[::-1]


def sp(n,largest):
    if n<3:
        return n
    while largest[n//2]:
        n //= largest[n//2]
    return n


def singular(n,largest):
    lo,hi = 13203*Q//10000,(13204*Q+9999)//10000
    for p in factor(n,largest):
        lo = lo*(p-1)//(p-2)
        hi = (hi*(p-1)+p-3)//(p-2)
    return lo,hi


def ap_direct(n,row,largest,primes,local=False):
    k = row['X'].bit_length()-1
    z,limit = row['z'],row['limit']
    assert (z-1)**8 < row['X'] <= z**8
    assert limit**9 <= row['X']**4 < (limit+1)**9
    loS,hiS = singular(n,largest)
    counts, vl, vh = ([0]*(limit+1) for _ in range(3))
    truth = rough = tail = 0
    # Rebuild the row one integer at a time. No convolution.
    for m in range(3,n,2):
        composite = bool(largest[m//2])
        q = sp(m,largest) if composite else m
        selected = composite and z<=q<=limit and n%q!=0
        if selected:
            counts[q] += 1
        p = n-m
        if p<3 or largest[p//2]:
            continue
        truth += not composite
        if q<z:
            continue
        a,b = logs(p)
        if p>=z:
            rough += a
            tail += composite and q>limit
        if selected:
            vl[q] += a
            vh[q] += b
    dhi = 0
    local_main = 0
    a0,b0 = 2*K,2*K
    for q in primes:
        if q>limit:
            break
        if local:
            low = a0*q*Q//(K*(q-1))
            high = ceil(Fraction(b0*q*Q,K*(q-1)))
            f = Fraction(q,q-1) if n%q==0 else 1-Fraction(1,(q-1)**2)
            a0 = int(a0*f)
            b0 = ceil(b0*f)
        else:
            low,high = loS,hiS
        c = counts[q]
        dhi += max(vh[q]*LH-c*low*SCALE,c*high*SCALE-vl[q]*LL)
        local_main += c*high
    norm = k*LH*SCALE
    gap = rough*LL-local_main*SCALE-dhi-(tail+1)*norm
    lower = -((-gap)//norm)
    ratio = ((((dhi+Q-1)//Q)*k*LH+SCALE-1)//SCALE +
             ((k*LH)**2+Q-1)//Q*tail)/(loS*n)
    assert lower<=truth
    if n==row.get('N_min_R'):
        assert gap==row['min_gap'] and lower==row['min_R']
    if n==row['full_100']['N_upper']:
        assert abs(ratio-row['full_100']['max_upper'])<=1.e-14
    if n==row['indiv_010']['N_upper']:
        assert abs((((dhi+Q-1)//Q*k*LH+SCALE-1)//SCALE)/(loS*n)
                   -row['indiv_010']['max_upper'])<=1.e-14
    return dict(N=n,bound=lower,actual=truth,H_upper=ratio)


def divisors(m,largest):
    # Only squarefree d matter. Negative integers encode a negative mu.
    values = [1]
    while m>1:
        p = largest[m//2] or m
        values += [-x*p for x in values]
        while not m%p:
            m //= p
    return values


def audit_scan(n,row,largest,primes):
    cut = row['B']
    assert cut**25<=row['X']**13<(cut+1)**25
    c = [0]*(cut+1)
    main = truth = 0
    for p in primes:
        if p>=n-1:
            break
        m = n-p
        values = divisors(m,largest)
        if len(values)==2:
            if m==-values[1]:
                truth += 1
            else:
                main -= logs(-values[1])[1]
        for signed in values:
            b = m//abs(signed)
            if signed==1 or b>cut:
                lo,hi = logs(b)
                main += lo if signed>0 else -hi
            elif b>1:
                c[b] += 1 if signed>0 else -1
    penalty = sum(abs(c[b])*logs(b)[1] for b in range(3,cut+1,2))
    ratio = penalty*481*logs(n)[1]
    if n==row['worst_N']:
        assert main==row['worst_main'] and penalty==row['worst_penalty']
    if n==row['scaled_N']:
        assert ratio==row['scaled_num']
        ss = 33*65536//25
        for q in factor(n,largest):
            ss = ss*(q-1)//(q-2)
        assert 4000*ss*n==row['scaled_den']
    lower = -((penalty-main)//(SCALE*(row['X'].bit_length()-1)))
    assert row['floor_G']<=lower<=truth
    return dict(N=n,bound=lower,actual=truth)


def product_constants():
    _,ps = lpf(100000)
    terms = [p*(p-1) for p in ps]
    num,den = prod(t-1 for t in terms),prod(terms)
    return K*num*99999//(den*100000),ceil(Fraction(K*num,den))


def audit_positive(row,largest,primes,constants):
    n = row['N_upper']
    k,cut = row['X'].bit_length()-1,row['B']
    assert cut**100<=row['X']**49<(cut+1)**100
    z = [0]*(cut+1)
    pi = 1
    for p in primes:
        if p>=n:
            break
        pi += 1
        m = n-p
        for d in divisors(m,largest):
            if d>1 and m<=d*cut:
                z[m//d] += 1
    a,c = constants
    for p in factor(n,largest):
        h = p*(p-1)-1
        a = a*(h+1)//h
        c = ceil(Fraction(c*(h+1),h))
    score = 0
    for b in range(1,cut+1,2):
        if gcd(b,n)>1:
            continue
        phi = b
        change = Fraction(1)
        for p in factor(b,largest):
            phi = phi*(p-1)//p
            change *= (1-Fraction(1,p*p))/(1-Fraction(1,p*(p-1)))
        low = (a*int(change*R)//R)*pi*U//(phi*K)
        high = ceil(Fraction(ceil(Fraction(c*ceil(change*R),R))*pi*U,phi*K))
        score += (k*SCALE-2*logs(b)[0])*max(2*U*z[b]-low,high-2*U*z[b])
    slo = singular(n,largest)[0]//(Q//(2*U))
    ratio = score*k*481/(slo*n*SCALE*1000)
    assert abs(ratio-row['max_upper'])<=1.e-14
    return dict(N=n,T_upper=ratio,Z1=z[1])


def check_bcert(row,largest,primes,constants):
    n,cut,top = row['N_min'],row['V'],row['U']
    k = row['X'].bit_length()-1
    y = 512*k
    pi,core,loss,truth = 1,0,0,0
    pos = [0]*(cut+1)
    for p in primes:
        if p>=n:
            break
        pi += 1
        m = n-p
        if m==1:
            continue
        ds = divisors(m,largest)
        if not largest[m//2]:
            truth += 1
        elif len(ds)==2:
            core -= 2*logs(-ds[1])[1]
        for sg in ds:
            b = m//abs(sg)
            l,h = logs(b)
            if b<=cut:
                core += (2*l-y) if sg==1 else max(0,y-2*h)
                if sg>1:
                    pos[b] += 1
                    if gcd(b,n)>1:
                        loss += 2*(y-2*l)
            elif b>top:
                core += (2*l-y) if sg>0 else (y-2*h)
            elif largest[m//2]:
                core -= max(y-2*l,2*h-y)
    assert core==row['worst_core'] and loss==row['worst_loss']
    a,c = constants
    for p in factor(n,largest):
        mult = Fraction(p*(p-1),p*(p-1)-1)
        a,c = int(a*mult),ceil(c*mult)
    weighted,pen = 0,0
    fine = 2**14
    for b in range(1,cut+1,2):
        if gcd(b,n)>1:
            continue
        phi,change = b,Fraction(1)
        for p in factor(b,largest):
            phi = phi//p*(p-1)
            change *= (1-Fraction(1,p*p))/(1-Fraction(1,p*(p-1)))
        u = y-2*logs(b)[0]
        weighted += ceil(Fraction(u*fine*ceil(R*change),R*phi))
        lo = (a*int(R*change)//R)*pi*U//(phi*K)
        hi = ceil(Fraction(ceil(Fraction(c*ceil(R*change),R))*pi*U,phi*K))
        pen += u*max(2*U*pos[b]-lo,hi-2*U*pos[b])
    basic = ceil(Fraction(ceil(Fraction(weighted*c,K))*pi,fine))
    assert basic==row['worst_basic']
    if k<=17:
        fee = ceil(Fraction(pen,U))
    else:
        hi = singular(n,largest)[1]
        fee = ceil(Fraction(row['T_upper_permille']*hi*n*1024,Q*k*480))
        assert fee>=ceil(Fraction(pen,U))
    assert fee==row['worst_cost']
    gap = core-loss-basic-fee
    assert row['min_gap']==gap
    assert ceil(Fraction(gap,k*1024))==row['min_R']<=truth
    return dict(N=n,bound=row['min_R'],actual=truth)


def verify(k,ap,base,scan,positive,profiles,local,cert,holdout,constants):
    x = 1<<k
    largest,primes = lpf(x)
    out = dict(X=x)
    if x in ap:
        row = ap[x]
        assert row['nonpositive']==0 and row['min_R']>0
        if x in base:
            for key in ('full_100','indiv_010','dyadic_010','group_100','tail_100','counts'):
                assert row[key]==base[x][key]
        for key in ('full_100','indiv_010','dyadic_010','group_100','tail_100'):
            assert sum(row[key][field] for field in ('passed','failed','uncertain'))==x//4
        ns = sorted(set([row['N_min_R'],row['full_100']['N_upper']]))
        out['ap'] = [ap_direct(n,row,largest,primes) for n in ns]
    if x in local:
        row = local[x]
        assert row['counts']==ap[x]['counts'] and row['tail_100']==ap[x]['tail_100']
        ns = sorted(set([row['indiv_010']['N_upper'],row['full_100']['N_upper']]))
        out['local'] = [ap_direct(n,row,largest,primes,True) for n in ns]
    if x in holdout:
        row = holdout[x]
        ns = sorted(set([row['N_min_R'],row['indiv_010']['N_upper'],row['full_100']['N_upper']]))
        out['holdout'] = [ap_direct(n,row,largest,primes,True) for n in ns]
    if x in cert:
        assert cert[x]['nonpositive']==0
        out['bcert'] = check_bcert(cert[x],largest,primes,constants)
    if x in scan:
        row = scan[x]
        assert row['nonpositive']==0
        ns = sorted(set([row['worst_N'],row['scaled_N']]))
        out['b'] = [audit_scan(n,row,largest,primes) for n in ns]
    if x in positive:
        out['positive'] = audit_positive(positive[x],largest,primes,constants)
        if x in ap:
            # The maximum of the ratios of positive int64 arrays was
            # selected with binary64 arithmetic. Pad by 1e-8 before the
            # outward rounding to 0.001, well above its rounding error.
            t = ceil(1000*(positive[x]['max_upper']+1.e-8))
            out['combined_upper_permille'] = t+ap[x]['Dp_upper_permille']
    if x in profiles:
        r = profiles[x]
        assert r['passed']+r['failed']+r['uncertain']==x//4
        n = r['N_lower']
        actual = sum(1 for p in primes if p<n-1 and largest[(n-p)//2]==0)
        out['profile_at_max_lower'] = dict(N=n,actual=actual)
    return out


if __name__=='__main__':
    parser = ArgumentParser()
    parser.add_argument('--powers',type=int,nargs='+',default=list(range(8,26)))
    parser.add_argument('--record',action='store_true')
    args = parser.parse_args()
    tables = [read(t) for t in ('complete','ap','scan','positive','profiles','local')]
    for t in ('positive_cert','holdout'):
        try:
            tables.append(read(t))
        except FileNotFoundError:
            tables.append({})
    constants = product_constants()
    if args.record:
        assert [max(t) for t in tables]==[2**24,2**23,2**23,2**23,2**24,2**24,2**23,2**25]
    out = open('u3r2_audit.jsonl','x',encoding='ascii') if args.record else None
    try:
        for k in args.powers:
            data = dumps(verify(k,*tables,constants))
            print(data,flush=True)
            if out:
                print(data,file=out,flush=True)
    finally:
        if out:
            out.close()
