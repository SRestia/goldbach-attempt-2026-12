"""Universal per-row certificates, independent of chosen coloring. Run after audit.py."""
from audit import N,D,domain,arb,math,csv,json,Path,divs,defaultdict,log
from bisect import bisect_left
assert __debug__
Q=10**30
def signed_min(values,pair):
    # Every independent choice of a or b is allowed. Round with outward error.
    a,b=pair
    if not values:return 0,0
    nums=[]
    for v in values:
        k=int((v*Q).mid().floor().unique_fmpz())
        assert abs(v*Q-k)<2
        nums.append(k)
    def sums(x):
        y=[0]
        for k in x:y=[i+c*k for c in pair for i in y]
        return y
    l=len(nums)//2
    y=sorted(sums(nums[l:]))
    best=10**100
    for s in sums(nums[:l]):
        j=bisect_left(y,-s)
        if j<len(y):best=min(best,abs(y[j]+s))
        if j:best=min(best,abs(y[j-1]+s))
    err=2*len(nums)*max(abs(a),abs(b))
    return max(0,best-err),best+err

def main():
    add=json.loads(Path('../LP1P/dual.json').read_bytes())['additional']
    keys=sorted(d for d,p,b,_ in add)
    rows=defaultdict(list)
    targets=set(keys)
    for m,a,b in domain():
        for d in targets.intersection(divs(a)):
            rows[d].append((m,b,D(b)))
    assert sorted(rows)==keys and max(map(len,rows.values()))==28
    single={d:lst[0][0] for d,lst in rows.items() if len(lst)==1}
    assert single=={36331:3015473,40321:7217459,44567:5660009}
    m,b,t=rows[40321][0]
    assert b==(89,233,461) and abs(t-log(N-m))<arb('1e-38')
    names=['sign','product','twist']
    stats={n:[] for n in names}
    with open('universal.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['d','edges','nonzero','odd_nonzero']+[n+k for n in names for k in ['_lo_e30','_hi_e30']])
        for d in keys:
            full=[v for m,b,v in rows[d] if not v.is_zero()]
            odd=[v for m,b,v in rows[d] if len(b)%2 and not v.is_zero()]
            v=[d,len(rows[d]),len(full),len(odd)]
            for n,coeff,arr in zip(names,[(-1,1),(-1,3),(-2,2)],[full,full,odd]):
                lo,hi=signed_min(arr,coeff)
                v.extend([lo,hi])
                stats[n].append((lo,hi,d,len(arr)))
            w.writerow(v)
    for n,s in stats.items():
        opt,upper,d,_=max(s)
        print(n,'certified nonzero',sum(t>0 for t,u,d0,k in s),'empty active',sum(k==0 for t,u,d0,k in s),
              'unresolved',[(d0,k) for t,u,d0,k in s if k and not t][:20],
              'max lower',d,opt/Q,upper/Q,'min positive',min(t/Q for t,u,d0,k in s if t))
if __name__=='__main__':main()
